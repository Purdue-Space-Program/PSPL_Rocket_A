#Pressure + thermal stresses and von Mises in the chamber wall (400K isotherm)
import os
import sys
import importlib.util

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid

script_folder = os.path.dirname(os.path.abspath(__file__))
repo_folder   = os.path.dirname(script_folder)
output_folder = os.path.join(script_folder, "Outputs_transient")
os.makedirs(output_folder, exist_ok=True)

sys.path.append(repo_folder)
import Vehicle_Level.vehicle_parameters as vehicle_parameters
import constants as c
parameters, _, _ = vehicle_parameters.main()

#reusing the wall conduction solver from the Bartz script
#(the file name has spaces in it so a normal import doesn't work, this loads it by its path instead)
bartz_spec = importlib.util.spec_from_file_location("bartz", os.path.join(script_folder, "Combustion Chamber Bartz Equation.py"))
bartz = importlib.util.module_from_spec(bartz_spec)
bartz_spec.loader.exec_module(bartz)

# INPUTS (from the Bartz script csvs)
contour       = np.loadtxt(os.path.join(repo_folder, "Chamber_Contour", "chamber_contour_meters.csv"), delimiter=",")
h_gas         = np.loadtxt(os.path.join(script_folder, "chamber_heat_transfer_coefficient.csv"), delimiter=",")  # [W/m^2-K]
T_aw          = np.loadtxt(os.path.join(script_folder, "chamber_ambient_temp.csv"), delimiter=",")               # [K] Adiabatic wall temp
wall_pressure = np.loadtxt(os.path.join(script_folder, "chamber_pressure.csv"), delimiter=",")                   # [Pa] Absolute gas static pressure

#table of how much yield strength is left at temperature, the steel gets a lot weaker when hot
prop_file = os.path.join(repo_folder, "LCA_Calcs", "Inputs", "physical_change.csv")
change_factor = np.loadtxt(prop_file, delimiter=",")   # [K, yield / room temp yield]

# MATERIAL PROPERTIES
# 1018 Steel (room temp values)
STEEL_K   = 51.9            # [W/(m*K)]     Thermal Conductivity
STEEL_S   = 2.4e8           # [Pa]          Yield Strength
STEEL_E   = 1.9e11          # [Pa]          Young's Modulus
STEEL_V   = 0.29            # [unitless]    Poisson's Ratio
STEEL_A   = 1.2e-5          # [1/K]         Thermal Expansion
T_REF     = 293             # [K]           Temp the room temp values are at

STEEL_A_SLOPE = 0.8e-8                                              # [1/K^2]   Thermal expansion slope (EN 1993-1-2)
E_TEMPS       = np.array([294, 478, 589, 700, 811, 922])            # [K]
E_FACTOR      = np.array([1.0, 0.949, 0.901, 0.823, 0.694, 0.524])  # [unitless] Young's modulus / room temp (ASME BPVC II-D TM-1)

# PARAMETERS
T_BURN         = parameters.burn_time   # [s]       Burn time
STRESS_FOS     = parameters.yield_FoS   # [unitless] Yield FoS
N_DEPTH        = 80                     # Points through the wall (finite volume nodes)
P_AMB          = c.ATM2PA               # [Pa]      Ambient pressure outside the chamber, sea level is the worst case for the nozzle
THERMAL_HOOP_ONLY = True                # True: thermal stress only in the hoop direction (pressure stress in all 3)
                                        # False: thermal stress in all 3 directions (radial, hoop, axial)


#these three look up a material property at a temperature
#np.interp holds the last table value past the end of the table, it doesn't extrapolate
def yield_strength(temp):
    return STEEL_S * np.interp(temp, change_factor[:, 0], change_factor[:, 1])


def youngs_modulus(temp):
    return STEEL_E * np.interp(temp, E_TEMPS, E_FACTOR)


def thermal_expansion(temp):
    return STEEL_A + STEEL_A_SLOPE * (temp - T_REF)


def von_mises(s_r, s_t, s_z):
    return np.sqrt(((s_r - s_t)**2 + (s_t - s_z)**2 + (s_z - s_r)**2) / 2)


def cylinder_stresses(r, T, p, E, a_exp, N_axial, cos_alpha):
    # thick walled cylinder, inner radius r[0], outer radius r[-1]
    # thermal: Timoshenko & Goodier, generalized plane strain (free ends)
    # pressure: Lame for hoop and radial, blow off load for axial
    # N_axial: [N] blow off load at this station, cos_alpha: [unitless] cos of the local wall slope
    a, b = r[0], r[-1]

    # THERMAL STRESS: hot face is compression, outer face is tension
    Tr        = T * r
    I_r       = np.concatenate(([0], np.cumsum((Tr[1:] + Tr[:-1]) / 2 * np.diff(r))))  # int_a^r T r dr
    I_b       = I_r[-1]  #integral across whole wall
    K_th      = E * a_exp / (1 - STEEL_V)
    with np.errstate(invalid="ignore", divide="ignore"):
        sig_r_th = K_th / r**2 * ((r**2 - a**2) / (b**2 - a**2) * I_b - I_r)
        sig_t_th = K_th / r**2 * ((r**2 + a**2) / (b**2 - a**2) * I_b + I_r - T * r**2)
    sig_z_th  = K_th * (2 * I_b / (b**2 - a**2) - T)

    # PRESSURE STRESS (Lame, outer pressure = 0)
    #hoop stress = A + B / r^2,   radial stress = A - B / r^2
    A         = p * a**2 / (b**2 - a**2)            # [Pa]
    B         = p * a**2 * b**2 / (b**2 - a**2)     # [Pa m^2]
    sig_t_p   = A + B / r**2                        # hoop (circumferential), max at the hot face
    sig_r_p   = A - B / r**2                        # radial, -p at the hot face and 0 at the outer face
    # axial = blow off load / wall ring area, where the wall thickness here is measured radially
    #cos^2(alpha) because F cos(alpha) = N, then sigma = F/(ring area) = N / (pi (b**2 - a**2) cos^2(alpha))
    sig_z_p   = np.full_like(r, N_axial / (np.pi * (b**2 - a**2) * cos_alpha**2))

    # add the thermal and pressure parts together in each direction
    if THERMAL_HOOP_ONLY:
        # pressure in all 3 directions, thermal only in the hoop direction
        s_r, s_t, s_z = sig_r_p, sig_t_th + sig_t_p, sig_z_p
    else:
        s_r, s_t, s_z = sig_r_th + sig_r_p, sig_t_th + sig_t_p, sig_z_th + sig_z_p

    # two von Mises versions:
    #   vm   = pressure + thermal, does the wall yield locally?
    #   vm_p = pressure only in ALL 3 directions, can pressure alone overload the wall?
    return {"r_th": sig_r_th, "t_th": sig_t_th, "z_th": sig_z_th,
            "r_p": sig_r_p, "t_p": sig_t_p, "z_p": sig_z_p,
            "vm": von_mises(s_r, s_t, s_z), "vm_p": von_mises(sig_r_p, sig_t_p, sig_z_p)}


def run_stress_case(N_axial, p_wall):
    # runs the stresses through the wall at every station for one load case
    # the temperature field is always the end of burn one, which is conservative for startup since the wall really starts cold
    keys = ["r_th", "t_th", "z_th", "r_p", "t_p", "z_p", "vm", "vm_p"]
    case = {"in":  {k: np.zeros(N) for k in keys},        # [Pa] at the hot (inner) face
            "out": {k: np.zeros(N) for k in keys},        # [Pa] at the outer face
            "margin": np.zeros(N), "margin_p": np.zeros(N),   # [unitless] smallest (yield / FoS) / von Mises in the wall
            "margin_amb": np.zeros(N), "margin_p_amb": np.zeros(N),  # [unitless] same, but with room temp (ambient) yield everywhere
            "vm_max": np.zeros(N), "allow_min": np.zeros(N)}  # [Pa] von Mises and yield / FoS at the worst point
    for i in range(N):
        r = r_inner[i] + depth_frac * design_wall         # [m] radius of each point through the wall
        #E and thermal expansion use the wall mean temp, the thermal stress formula needs them to be one value through the wall
        S = cylinder_stresses(r, T_field[i], p_wall[i], youngs_modulus(T_mean[i]), thermal_expansion(T_mean[i]),
                              N_axial[i], cos_alpha[i])
        for k in keys:
            case["in"][k][i], case["out"][k][i] = S[k][0], S[k][-1]

        #the strongest stress might not be the problem, the hot face has the least strength
        #so check every point through the wall and keep whichever one is closest to failing
        allow  = yield_strength(T_field[i]) / STRESS_FOS
        margin = allow / S["vm"]
        worst  = np.argmin(margin)
        case["margin"][i], case["vm_max"][i], case["allow_min"][i] = margin[worst], S["vm"][worst], allow[worst]
        case["margin_p"][i] = np.min(allow / S["vm_p"])
        # ambient vs hot: same stresses, but yield at room temp instead of at the local wall temp
        case["margin_amb"][i]   = np.min(STEEL_S / STRESS_FOS / S["vm"])
        case["margin_p_amb"][i] = np.min(STEEL_S / STRESS_FOS / S["vm_p"])
    return case


# --- CALCULATIONS ---
#contour geometry
x_wall   = contour[:, 0]                 # [m] Axial position
r_inner  = contour[:, 1]                 # [m] Inner radius
throat   = np.argmin(r_inner)            # index of the smallest radius
x_rel    = x_wall - x_wall[throat]       # [m] Axial position relative to throat
N        = len(x_wall)                   # number of axial stations

# STEP 1: temperature through the current design wall at end of burn
design_wall = (parameters.chamber_outer_diameter - parameters.chamber_inner_diameter) / 2  # [m]
_, T_field  = bartz.wall_temperature_field(h_gas, T_aw, r_inner, design_wall, STEEL_K, T_BURN, n_nodes=N_DEPTH)  # [K] rows = stations, columns = depth
depth_frac  = np.linspace(0, 1, N_DEPTH)             # fraction of the wall thickness, 0 = hot face and 1 = outer face
T_hot, T_outer, T_mean = T_field[:, 0], T_field[:, -1], np.trapezoid(T_field, depth_frac, axis=1)

# STEP 2: blow off load
# Imagine slicing the chamber at station x and looking at the piece downstream of the cut. Add up the gas pressure pushing
# on that piece of wall along the chamber axis, and the wall at the cut has to carry that force.
#   converging wall: r shrinks going aft, gas pushes the wall aft -> tension, pulls the nozzle off
#   diverging wall:  r grows going aft, gas pushes the wall forward -> compression, holds the nozzle on (this is the nozzle's thrust)
#   straight wall:   r doesn't change, gas pushes purely outward, so N stays constant
# This only holds downstream of where thrust leaves the engine, it assumes the thrust mount is near the injector
chamber_area = np.pi * r_inner**2                    # [m^2] Inner flow area at each station
wall_slope   = np.gradient(r_inner, x_wall)          # [m/m] dr/dx, negative = converging, positive = diverging
cos_alpha    = 1 / np.sqrt(1 + wall_slope**2)        # [unitless] cos of the wall angle, from tan(alpha) = dr/dx

# Case 1, steady firing: integrate the real pressure profile from the exit up to each station.
# Going backwards from the exit flips the sign of the integral, which is the minus sign in N(x)
N_steady = cumulative_trapezoid((wall_pressure - P_AMB)[::-1], chamber_area[::-1], initial=0)[::-1]   # [N] + = tension

# Case 2, startup (conservative): the whole converging section sees full chamber pressure and the
# diverging section doesn't help at all, like right as the engine lights before the nozzle is flowing.
# Upstream of the throat that integral is just (p_c - p_amb) * (area here - throat area), and it's 0 past the throat
upstream   = np.arange(N) <= throat
P_C        = parameters.chamber_pressure                                                # [Pa] Absolute
N_startup  = np.where(upstream, (P_C - P_AMB) * (chamber_area - chamber_area[throat]), 0.0)   # [N] + = tension
p_startup  = np.where(upstream, P_C, wall_pressure)                                     # [Pa] Same assumption for the hoop stress

# STEP 3: stresses, one run for each load case
steady  = run_stress_case(N_steady, wall_pressure)
startup = run_stress_case(N_startup, p_startup)

#the plots use steady firing as the main case, since it goes with the end of burn temps
stress_in, stress_out   = steady["in"], steady["out"]
vm_max, allow_min       = steady["vm_max"], steady["allow_min"]
yield_hot               = yield_strength(T_hot)      # [Pa] Yield at the hot face, the weakest steel in the wall
yield_outer             = yield_strength(T_outer)    # [Pa] Yield at the outer face


# plots
figs = {}          # every figure goes in here, the name is what its png gets called at the bottom
IN = c.M2IN
PSI = c.PA2PSI

# Pressure stress, all 3 directions at each axial station (steady firing)
# hoop and radial change through the wall so they're shown at both faces, radial is 0 at the outer face so only the hot face is drawn
fig, ax = plt.subplots(figsize=(9, 5)); figs["pressure_stress"] = fig
ax.plot(x_rel * IN, stress_in["t_p"] * PSI, color="#d41e11", linewidth=1.5, label="Hoop, hot face")
ax.plot(x_rel * IN, stress_out["t_p"] * PSI, color="#d41e11", linewidth=1, linestyle="--", label="Hoop, outer face")
ax.plot(x_rel * IN, stress_in["r_p"] * PSI, color="#1f4e9c", linewidth=1.5, label="Radial, hot face (= -p)")
ax.plot(x_rel * IN, stress_in["z_p"] * PSI, color="#2a9d3c", linewidth=1.5, label="Axial (same through the wall)")
ax.axhline(0, color="black", linewidth=0.5)
ax.axvline(0, color="gray", linewidth=0.5)
ax.set_xlabel("Axial Position Relative to Throat (in)"); ax.set_ylabel("Stress (psi)")
ax.set_title("Pressure Stress (Steady Firing)"); ax.grid(True); ax.legend()

# Thermal stress at each axial station
fig, ax = plt.subplots(figsize=(9, 5)); figs["thermal_stress"] = fig
ax.plot(x_rel * IN, stress_in["t_th"] * PSI, color="#d41e11", linewidth=1.5, label="Hoop, hot face")
ax.plot(x_rel * IN, stress_out["t_th"] * PSI, color="#1f4e9c", linewidth=1.5, label="Hoop, outer face")
if not THERMAL_HOOP_ONLY:
    # radial thermal is 0 at both faces, so only axial gets added
    ax.plot(x_rel * IN, stress_in["z_th"] * PSI, color="#d41e11", linewidth=1, linestyle="--", label="Axial, hot face")
    ax.plot(x_rel * IN, stress_out["z_th"] * PSI, color="#1f4e9c", linewidth=1, linestyle="--", label="Axial, outer face")
ax.axhline(0, color="black", linewidth=0.5)
ax.axvline(0, color="gray", linewidth=0.5)
ax.set_xlabel("Axial Position Relative to Throat (in)"); ax.set_ylabel("Stress (psi)")
ax.set_title("Thermal Stress (End of Burn)"); ax.grid(True); ax.legend()

# Von Mises plots (one has )
# both use the steady firing load. Each has the stress at the hot and outer face, the dashed line
# of the same color is the allowable stress at that same face, the stress line going over its dashed line is a fail
# the gray dotted line is room temp (ambient) yield / FoS, to compare against the hot yield
for key, vm_key, title in [
    ("von_mises_with_thermal", "vm",   "Von Mises"),
    ("von_mises_pressure_only", "vm_p", "Von Mises (Pressure Only)"),
]:
    fig, ax = plt.subplots(figsize=(9, 5)); figs[key] = fig
    ax.plot(x_rel * IN, stress_in[vm_key] * PSI, color="#d41e11", linewidth=1.5, label="Hot face von Mises")
    ax.plot(x_rel * IN, stress_out[vm_key] * PSI, color="#1f4e9c", linewidth=1.5, label="Outer face von Mises")
    ax.plot(x_rel * IN, yield_hot / STRESS_FOS * PSI, color="#d41e11", linewidth=1, linestyle="--",
            label=f"Hot face yield / {STRESS_FOS}")
    ax.plot(x_rel * IN, yield_outer / STRESS_FOS * PSI, color="#1f4e9c", linewidth=1, linestyle="--",
            label=f"Outer face yield / {STRESS_FOS}")
    ax.axhline(STEEL_S / STRESS_FOS * PSI, color="gray", linewidth=1, linestyle=":",
               label=f"Room temp yield / {STRESS_FOS}")
    ax.axvline(0, color="gray", linewidth=0.5)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Axial Position Relative to Throat (in)"); ax.set_ylabel("Stress (psi)")
    ax.set_title(title); ax.grid(True); ax.legend(loc="upper left" if vm_key == "vm" else "center left")   # keeps it off the lines


# printing stuff (thanks claude)
print(f"Design wall: {design_wall*IN:.3f} in")
print(f"End of burn: max hot face {T_hot.max():.0f} K, max mean {T_mean.max():.0f} K, max outer face {T_outer.max():.0f} K")

print(f"\nMax pressure stress (steady): hoop {stress_in['t_p'].max()*PSI:.0f} psi, radial {stress_in['r_p'].min()*PSI:.0f} psi, "
      f"axial {stress_in['z_p'].max()*PSI:.0f} psi")
print(f"Max thermal hoop stress: hot face {stress_in['t_th'].min()*PSI:.0f} psi, outer face {stress_out['t_th'].max()*PSI:.0f} psi")

print(f"\nMin von Mises margin (yield / {STRESS_FOS} / von Mises, below 1 is a fail):")
for label, case, key in [("With thermal, steady", steady, "margin"), ("With thermal, startup", startup, "margin"),
                         ("Pressure only, steady", steady, "margin_p"), ("Pressure only, startup", startup, "margin_p")]:
    i_min = np.argmin(case[key])
    print(f"  {label}: {case[key][i_min]:.2f} at {x_rel[i_min]*IN:.2f} in from throat")
print(f"\nAmbient vs hot yield (steady firing, min margin):")
for label, k_hot, k_amb in [("With thermal", "margin", "margin_amb"), ("Pressure only", "margin_p", "margin_p_amb")]:
    print(f"  {label}: hot yield {steady[k_hot].min():.2f}, ambient yield {steady[k_amb].min():.2f}")
fails = vm_max > allow_min

#export plots
for name, fig in figs.items():
    fig.tight_layout()
    fig.savefig(os.path.join(output_folder, f"{name}.png"), dpi=200)

#plt.show()
