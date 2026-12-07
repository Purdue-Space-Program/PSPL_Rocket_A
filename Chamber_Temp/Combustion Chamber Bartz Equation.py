from math import exp, erfc, erf, pi
from scipy.optimize import fsolve
from scipy.linalg import solve_banded # EDIT: added for the wall conduction solve
from dataclasses import dataclass

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

chamber_contour_csv_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "Chamber_Contour", "chamber_contour_meters.csv"))

#MORE CONSERVATIVE O/F Ratio
OF_RATIO = 0.77
ISOTHERM_TEMP = 400 #Kelvin


import Vehicle_Level.vehicle_parameters as vehicle_parameters
import constants as c

os.environ["CEA_USE_LEGACY"] = "1" # https://github.com/civilwargeeky/CEA_Wrap/issues/8
import CEA_Wrap as CEA

parameters, wet_mass_distribution, dry_mass_distribution = vehicle_parameters.main()
def main():
    #cylinder part of the chamber geometry parameters
    D_star = parameters.chamber_throat_diameter #throat diameter (m) 
    A_star = pi * (D_star / 2)**2 #throat area (m^2)

    chamber_contour = np.loadtxt(chamber_contour_csv_path, delimiter=',')
    station_depths = chamber_contour[:, 0]
    station_inner_radii = chamber_contour[:, 1]

    #aligning axial positions to the throat
    throat_index = np.argmin(station_inner_radii)
    x_relative = station_depths - station_depths[throat_index]

    station_areas = np.pi * (station_inner_radii**2)
    station_area_ratios = station_areas / A_star

    #initializing arrays to store Mach number, heat transfer coefficient, and surface temperature values for full chamber + nozzle
    csv_folder = os.path.dirname(os.path.abspath(__file__))
    Mach_total = np.zeros_like(station_area_ratios) #mach number at each axial position
    h_total = np.loadtxt(os.path.join(csv_folder, "chamber_heat_transfer_coefficient.csv"),delimiter=",",) #heat transfer coefficient at each axial position
    Temp_surface_total = np.loadtxt(os.path.join(csv_folder, "chamber_temp.csv"),delimiter=",",) #surface temperature at each axial position
    T_infinty_total = np.loadtxt(os.path.join(csv_folder, "chamber_ambient_temp.csv"),delimiter=",",) #ambient temperature at each axial position
    Heat_flux_total = np.loadtxt(os.path.join(csv_folder, "chamber_heat_flux.csv"),delimiter=",",) #heat flux at each axial position
    c_star_total = np.zeros_like(station_area_ratios) #characteristic exhaust velocity at each axial position
    Twg_total = np.zeros_like(station_area_ratios) #adiabatic wall temperature at each axial position
    P_total = np.loadtxt(os.path.join(csv_folder, "chamber_pressure.csv"),delimiter=",",) #pressure at each axial position
    T_static_total = np.zeros_like(station_area_ratios) #static temperature at each axial position
    c_visc_total = np.zeros_like(station_area_ratios) #dynamic viscosity at each axial position

    cea_results = RunCEA(parameters.chamber_pressure, "ipa", "liquid oxygen", OF_RATIO) # EDIT: was parameters.OF_ratio

    #now calculating Mach number, heat transfer coefficient, and surface temperature at each position along the chamber length
    for station_index, A_ratio in enumerate(station_area_ratios):
        

        gamma_loc = cea_results["gamma"] #specific heat ratio
        Pr_loc = cea_results["pran"] #prandtl number
        cp_loc = cea_results["cp"] * 1000 #specific heat J/(kg * K)
        #visc_loc = cea_results["visc"] #dynamic viscosity from CEA
        cstar_loc = cea_results["c_star"] #characteristic exhaust velocity (m/s)
        t_loc = cea_results["c_t"] #stagnation temperature (K)
        #P_loc = cea_results["p"] * c.BAR2PA #chamber pressure in Pascals from CEA
        mach_loc = cea_results["mach"] #mach number from CEA

        
        if station_index == throat_index:

            M_local = 1.0

        else:
            if station_index < throat_index:

                branch = "subsonic" 
                initial_guess = 0.02 if station_index == 0 else Mach_total[station_index -1]
            else:
                branch = "supersonic"
                initial_guess = 1.0 if station_index == len(station_area_ratios) - 1 else Mach_total[station_index -1]

        M_local = calculating_MachNumber(gamma = gamma_loc, area_ratio_value = A_ratio, initial_guess = initial_guess, branch = branch)
        Mach_total[station_index] = M_local 
        
        Dt = parameters.chamber_throat_diameter  # throat diameter
        T_static = t_loc / (1 + (((gamma_loc - 1)/2) * M_local**2)) #static temperature at the local axial point (K)
        P_loc = (parameters.chamber_pressure) / ((1 + (((gamma_loc - 1)/2) * M_local**2)) ** (gamma_loc/(gamma_loc-1))) #static pressure at the local axial point (Pascals)

        visc_loc = viscosity_calc(
            T = T_static, #static temperature at the local axial point (K)
            T_ref = cea_results["c_t"], #stagnation temperature from CEA (K)
            mu_ref = cea_results["visc"], #dynamic viscosity from CEA at the stagnation temperature (Pascal - seconds)
            S = 110.4 #Sutherland's constant for combustion gases (K)
        )

        T_wall = 300
        for _ in range(50):
            h_local = heat_transfer_coefficient(
                Dt = Dt,  # throat diameter
                Rt = ((1.5 * (parameters.chamber_throat_diameter/2)) + (0.382 *(parameters.chamber_throat_diameter/2) )) / 2,     #radius of throat curve (m)
                Pr = Pr_loc, #Prandtl number of the combustion gas (n/a)
                gamma = gamma_loc, #specific heat ratio of the combustion gas (n/a)
                c_star = cstar_loc, #characteristic exhaust velocity (m/s)
                T0 = t_loc, #stagnation temperature of the combustion gas ((K))
                Twg = T_wall,
                Cp = cp_loc, #specific heat at constant pressure of the combustion
                P0 = parameters.chamber_pressure, #chamber pressure (Pascals)
                mu = visc_loc, #dynamic viscosity of the combustion gas (Pascal - seconds)
                M = M_local, #Mach number at the local axial point (no units)
                local_Area_ratio = A_ratio #area ratio at the local axial point (no units)
                )
            h_total[station_index] = h_local

            Temp_surface_total[station_index] = temperature_surface_calculation(
                heat_transfer_coefficient_value = h_total[station_index],
                axial_position = station_depths[station_index],
                T_infinity = recovery_temperature(T_static, gamma_loc, M_local, Pr_loc), #chamber temperature (K)
                k = 51.9, #thermal conductivity of the chamber wall material (W/(m*K)) #1018 Steel
                t = parameters.burn_time #s, burn time
            )

            if abs(Temp_surface_total[station_index] - T_wall) < 0.01:
                break
            T_wall = Temp_surface_total[station_index]

        Heat_flux_total[station_index] = heat_flux_calc(
            h = h_total[station_index], #Bartz heat transfer coefficient (W/m^2 K)
            T_aw = recovery_temperature(T_static, gamma_loc, M_local, Pr_loc), #adiabatic wall temperature (K)
            T_w = Temp_surface_total[station_index] #surface temperature (K)
        )
        
        T_static_total[station_index] = T_static
        T_infinty_total[station_index] = recovery_temperature(T_static, gamma_loc, M_local, Pr_loc)
        c_star_total[station_index] =  cstar_loc
        Twg_total[station_index] = recovery_temperature(T_static, gamma_loc, M_local, Pr_loc)
        P_total[station_index] = P_loc
        c_visc_total[station_index] = visc_loc


    ###NEW#####
    #trying to see how the heat penetrates into the wall thickness at each station, using transient conduction through the wall thickness
    wall_thickness = (parameters.chamber_outer_diameter - parameters.chamber_inner_diameter) / 2 #wall thickness (m)
    wall_depths, wall_temps = wall_temperature_field(
        h_values = h_total,
        T_aw_values = T_infinty_total,
        inner_radii = station_inner_radii,
        wall_thickness = wall_thickness,
        k = 51.9, #thermal conductivity of the chamber wall material (W/(m*K)) #1018 Steel
        t = parameters.burn_time #s, burn time
    )
    isotherm_depths = isotherm_depth(wall_depths, wall_temps, ISOTHERM_TEMP)

    #temperature field in the wall at the end of the burn (x_relative puts the throat at 0)
    #Doesnt include the temp after burn 
    X_grid = np.repeat(x_relative[:, None], len(wall_depths), axis=1) * c.M2IN
    R_grid = (station_inner_radii[:, None] + wall_depths[None, :]) * c.M2IN


    #I used AI to plot this graph lol idk syntax
    fig, ax = plt.subplots(figsize=(11, 4.5))
    field = ax.pcolormesh(X_grid, R_grid, wall_temps, shading="gouraud", cmap="inferno", vmin=300)
    ax.contour(X_grid, R_grid, wall_temps, levels=[ISOTHERM_TEMP], colors="deepskyblue", linewidths=1.5)
    ax.plot([], [], color="deepskyblue", label=f"{ISOTHERM_TEMP} K isotherm")
    fig.colorbar(field, ax=ax, label="Temperature (K)", shrink=0.8)
    ax.set_xlabel("Axial Position Relative to Throat (in)")
    ax.set_ylabel("Radius (in)")
    ax.set_title(f"Final Wall Temperature Field with Isotherm (t = {parameters.burn_time} s, OF = {OF_RATIO})")
    ax.set_aspect("equal")
    ax.legend(loc="upper right")
    plt.tight_layout()
    plt.show()

    plt.figure()
    for T_iso in [350, ISOTHERM_TEMP, 500]:
        plt.plot(x_relative * c.M2IN, isotherm_depth(wall_depths, wall_temps, T_iso) * c.M2IN, label=f"{T_iso} K isotherm depth")
    plt.axhline(wall_thickness * c.M2IN, color="gray", linewidth=1, label="Wall thickness")
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Depth Into Wall (in) ")
    plt.title("Heat Penetration Depth vs Axial Position")
    plt.legend()
    plt.grid(True)
    plt.show()
    #(end)

    #plots for additional outputs
    plt.figure()
    plt.plot(station_depths * c.M2IN, Temp_surface_total)
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Inner Wall Temperature (K) ")
    plt.title("Inner Wall Temperature vs Axial Position")
    plt.grid(True)
    plt.show()

    plt.figure()
    plt.plot(station_depths * c.M2IN, h_total)
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Heat Transfer Coefficient (W/m^2 K) ")
    plt.title("Heat Transfer Coefficient vs Axial Position")
    plt.grid(True)
    plt.show()

    #viscosity matches up
    ''''
    plt.figure()
    plt.plot(station_depths * c.M2IN, c_visc_total)
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Dynamic Viscosity (Pascal - seconds) ")
    plt.title("Dynamic Viscosity vs Axial Position")
    plt.grid(True)
    plt.show()
    '''

    #gas temperature matches up
    '''
    plt.figure()
    plt.plot(station_depths * c.M2IN, T_static_total)
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Static Temperature (K) ")
    plt.title("Static Temperature vs Axial Position")
    plt.grid(True)
    plt.show()
    '''

    #pressure matches up
    '''
    plt.figure()
    plt.plot(station_depths, P_total * c.PA2PSI)
    plt.xlabel("Axial Position Relative to Throat (m) ")
    plt.ylabel("Pressure (psi) ")
    plt.title("Pressure vs Axial Position")
    plt.grid(True)
    plt.show()
    '''

    #recovery temp matches up
    '''
    plt.figure()
    plt.plot(station_depths * c.M2IN, Twg_total)
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Adiabatic Wall Temperature (K) ")
    plt.title("Adiabatic Wall Temperature vs Axial Position")
    plt.grid(True)
    plt.show()
    '''
    
    #c_star matches up
    '''
    plt.figure()
    plt.plot(station_depths * c.M2IN, c_star_total)
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Characteristic Exhaust Velocity (m/s) ")
    plt.title("Characteristic Exhaust Velocity vs Axial Position")
    plt.grid(True)
    plt.show()
    '''
    #mach number matches up
    '''
    plt.figure()
    plt.plot(station_depths * c.M2IN, Mach_total)
    plt.xlabel("Axial Position Relative to Throat (in) ")
    plt.ylabel("Mach Number ")
    plt.title("Mach Number vs Axial Position")
    plt.grid(True)
    plt.show()
    '''
    print("max temp in Kelvin:", max(Temp_surface_total))
    print("max heat transfer coefficient:", max(h_total))
    print("combustion temp", cea_results["c_t"])
    #Wall conduction stuff
    print("max wall inner surface temp from conduction solve (K):", wall_temps[:, 0].max())
    print("max wall outer surface temp from conduction solve (K):", wall_temps[:, -1].max())
    print(f"max {ISOTHERM_TEMP} K isotherm depth (in):", isotherm_depths.max() * c.M2IN)

    
    #saving data to csvs
    
    #inner (gas side) wall surface temperature (K)
    temp_array = np.transpose(np.array([wall_temps[:, 0]]))
    np.savetxt("chamber_temp.csv", temp_array, delimiter=',')

    #heat flux at each axial position (W/m^2)
    heat_flux_array = np.transpose(np.array([heat_flux_calc(h_total, T_infinty_total, wall_temps[:, 0])]))
    np.savetxt("chamber_heat_flux.csv", heat_flux_array, delimiter=',')

    #adiabatic wall (recovery) temperature (K)
    ambient_temp_array = np.transpose(np.array([T_infinty_total]))
    np.savetxt("chamber_ambient_temp.csv", ambient_temp_array, delimiter=',')

    #heat transfer coefficient at each axial position (W/m^2 K)
    heat_transfer_coefficient_array = np.transpose(np.array([h_total]))
    np.savetxt("chamber_heat_transfer_coefficient.csv", heat_transfer_coefficient_array, delimiter=',')

    #static pressure of the gas at each axial position (Pa)
    pressure_array = np.transpose(np.array([P_total]))
    np.savetxt("chamber_pressure.csv", pressure_array, delimiter=',')
    
    

def RunCEA(
    chamber_pressure,
    fuel_name,
    oxidizer_name,
    OF_Ratio,
):
    chamber_pressure = chamber_pressure * c.PA2BAR  # convert to bar for CEA input

    # convert regular string for propellants to what CEA_wrap uses
    if fuel_name == "ethanol":
        CEA_fuel_name = CEA.Fuel("C2H5OH(L)", temp=290)
    elif fuel_name == "kerosene":
        CEA_fuel_name = CEA.Fuel("Jet-A(L)", temp=290)
    elif fuel_name == "ipa":
        CEA_fuel_name = CEA.Fuel("C3H8O,2propanol", temp=290)
    else:
        raise ValueError(f"{fuel_name} not supported")

    if oxidizer_name == "liquid oxygen":
        CEA_oxidizer_name = CEA.Oxidizer("O2(L)", temp=90) # 90 K is temperature of oxidizer upon injection into combustion (same as copperhead's sizing)
    else:
        raise ValueError(f"{oxidizer_name} not supported")

    exit_pressure = 1 # [bar]
    pressure_ratio = chamber_pressure / exit_pressure # assume exit pressure is constantly at the pressure of air a bit above sea level

    rocket = CEA.RocketProblem(
        pressure =       chamber_pressure,
        pip =            pressure_ratio, # pip is "Pressure ratio of chamber pressure to exit pressure." github.com/civilwargeeky/CEA_Wrap/blob/main/README.md#rocket-problem-constructor-additional-parameters
        materials =      [CEA_fuel_name, CEA_oxidizer_name],
        o_f =            OF_Ratio,
        pressure_units = "bar",
        analysis_type= "frozen",
    )

    cea_results = rocket.run()

    #print ("CEA result keys:", list(cea_results.keys()))

    return{
        "gamma": cea_results.c_gamma,
        "c_t":   cea_results.c_t,
        "visc":  cea_results.c_visc,
        "cp":    cea_results.c_cp,
        "pran":  cea_results.c_pran,
        "c_star": cea_results.cstar,
        "p":     cea_results.p,
        "mach":  cea_results.mach,
    }
    
def recovery_temperature(T_static, gamma, M, Pr):

    r = Pr ** (1/2)
    T_r = T_static * (1 + ((r*(gamma-1)/2) * M**2))

    return T_r


def calculating_MachNumber(gamma, area_ratio_value, initial_guess, branch):

    def f(M):
        Mach_function_part1 = ((gamma + 1)/2)**(-(gamma + 1)/(2*(gamma-1)))
        Mach_function_part2 = (1/M) * ((1 + (((gamma - 1)/2) * M**2)) ** ((gamma + 1)/(2*(gamma-1))))
        Mach_function = (Mach_function_part1 * Mach_function_part2) - area_ratio_value
        return Mach_function

    guess = initial_guess

    
    if branch == "subsonic":
        guess = min(0.8, max(0.05, guess))

    else:
        guess = max(1.1, guess)
    
    M_solution = fsolve(f, guess)
    return float(M_solution[0])


def heat_transfer_coefficient(Dt, Rt, Pr, gamma, c_star, T0, Twg, Cp, P0, mu, M, local_Area_ratio):
    # sigma (Bartz correction)
    sigma_parentheses1 = ((0.5 * (Twg / T0) * (1 + (((gamma - 1) * M**2)/2))) + 0.5) ** 0.68
    sigma_parentheses2 = (1 + (((gamma - 1)/2) * (M**2))) ** 0.12
    sigma = 1.0 / (sigma_parentheses1 * sigma_parentheses2)

    # Bartz core terms 
    heat_transfer_term1 = 0.026 / (Dt ** 0.2)
    heat_transfer_term2 = ((mu ** 0.2) * Cp) / (Pr ** 0.6)
    heat_transfer_term3 = (P0 / (c_star)) ** 0.8
    heat_transfer_term4 = (Dt / Rt) ** 0.1

    # using inverse of local_Area_ratio so heat goes up as A goes down 
    area_factor = (1/local_Area_ratio) ** 0.9

    bartz_equation = heat_transfer_term1 * heat_transfer_term2 * heat_transfer_term3 * heat_transfer_term4 * area_factor * sigma

    return bartz_equation
    

def temperature_surface_calculation(heat_transfer_coefficient_value, axial_position, T_infinity, k, t = parameters.burn_time):
    Ti = 300 #K, initial temperature of the chamber wall
    alpha = thermal_diffusivity_calc(k) #thermal diffusivity of the chamber wall material (m^2/s)

    term_conduction = k / ((pi * alpha * t) ** 0.5)     # conduction resistance term
    Ts = (heat_transfer_coefficient_value * T_infinity + term_conduction * Ti) / (heat_transfer_coefficient_value + term_conduction)

    return Ts
    
def thermal_diffusivity_calc(k = 51.9): #thermal diffusivity of 1018 Stainless Steel 
    rho = 7.87*1000 #kg/m^3
    C_p = 0.486*1000 #J/kg-K

    alpha = k / (rho * C_p)
    return alpha

def heat_flux_calc(h, T_aw, T_w):

    q = h * (T_aw - T_w)

    return q

def viscosity_calc(T, T_ref, mu_ref, S):

    mu = mu_ref * ((T / T_ref) ** 1.5) * ((T_ref + S) / (T + S))

    return mu


def wall_temperature_field(h_values, T_aw_values, inner_radii, wall_thickness, k, t, n_nodes = 60, n_steps = 500):
    # 1D transient radial conduction through the wall at each station (implicit finite volume)
    # inner wall: convection from the hot gas, outer wall: adiabatic (heat stays in the wall, conservative)
    Ti = 300 #K, initial temperature of the chamber wall
    alpha = thermal_diffusivity_calc(k) #thermal diffusivity of the chamber wall material (m^2/s)
    dt = t / n_steps #time step (s)
    dr = wall_thickness / (n_nodes - 1) #radial node spacing (m)
    depths = np.linspace(0, wall_thickness, n_nodes) #depth into the wall from the inner surface (m)

    temps = np.zeros((len(inner_radii), n_nodes))
    for station_index, r_inner in enumerate(inner_radii):
        r = r_inner + depths
        r_face = r[:-1] + dr / 2 #radii of the faces between nodes (m)

        volume = r * dr #per radian per unit length (m^2)
        volume[0] = (r[0] + dr / 4) * dr / 2 #half cells at the boundaries
        volume[-1] = (r[-1] - dr / 4) * dr / 2
        storage = volume / (alpha * dt) #(m^2 / (m^2/s * s)) -> multiplies T, conduction terms divided by k
        conductance = r_face / dr

        # banded matrix (upper, main, lower) for the implicit step
        bands = np.zeros((3, n_nodes))
        bands[1] = storage
        bands[1, :-1] += conductance
        bands[1, 1:] += conductance
        bands[0, 1:] = -conductance
        bands[2, :-1] = -conductance
        convection = h_values[station_index] * r_inner / k
        bands[1, 0] += convection

        T = np.full(n_nodes, float(Ti))
        for _ in range(n_steps):
            rhs = storage * T
            rhs[0] += convection * T_aw_values[station_index]
            T = solve_banded((1, 1), bands, rhs)
        temps[station_index] = T

    return depths, temps


def isotherm_depth(depths, temps, T_iso):
    # depth where the wall temperature drops below T_iso at each station (0 if the surface is below T_iso)
    iso_depths = np.zeros(temps.shape[0])
    for station_index, T in enumerate(temps):
        if T[0] < T_iso:
            continue
        if T[-1] >= T_iso:
            iso_depths[station_index] = depths[-1]
            continue
        below = np.argmax(T < T_iso)
        iso_depths[station_index] = np.interp(T_iso, [T[below], T[below - 1]], [depths[below], depths[below - 1]])
    return iso_depths


if __name__ == "__main__":
    main()
