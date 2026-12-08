import sys
import os
import matplotlib.pyplot as plt
import numpy as np

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
from constants import *
import Vehicle_Level.vehicle_parameters as vehicle_parameters


def tensile_from_area(diameter, pressure):
    return (((diameter*diameter/4.0)*np.pi) * pressure)

def tensile_from_o_ring(diameter, required_compression_per_linear_inch):
    return (diameter*np.pi) * required_compression_per_linear_inch

def upper_preload(diameter, proof, preload_percent):
    area = np.pi * (diameter*diameter/4)
    return ((area*proof)*preload_percent)

def lower_preload(diameter, proof, preload_percent, torque_variation):
    return (upper_preload(diameter, proof, preload_percent)/(1+torque_variation))*(1-torque_variation)

def bolts(force, preload):
    return force/preload

def sum_forces(array, safety):
    net = 0
    for i in array:
        net = net + i
    return net * safety   

def diameter(ratio, bolt, nut, ID, wall):
    radius = ID/2 + wall + nut/2 + bolt*ratio
    return 2*radius

def MOS(calculated, actual):
    return (actual - calculated)/calculated










if __name__ == "__main__":
    

    parameters, wet_mass_distribution, dry_mass_distribution = vehicle_parameters.main()    
    proof_stress = 140000
    safety_factor = 1.4*1.15
    preload_percent = 0.75
    torque_variation = 0.25
    #Pathfinder
    bolt_major_diameter_main = 0.19
    bolt_minor_diameter_main = 0.1528
    bolt_major_diameter_pintle = 0.1640
    bolt_minor_diameter_pintle = 0.1279
    chamber_diameter = 4.9
    pintle_diameter = 0.98
    chamber_wall_thickness = 0.25
    chamber_pressure = 250
    #CMS
    #bolt_diameter_plates_major = 0.25
    #bolt_diameter_plates_minor = 0.2075
    #chamber_diameter = 5.05
    #chamber_pressure = 200
    nut_diameter_main = bolt_major_diameter_main*2.5
    ED_ratio = 1.5
    O_ring_160_OD = 5.44302
    O_ring_155_OD = 4.193
    O_ring_125_OD = 1.505
    O_ring_109_OD = 0.505

    force_manifold_pressure = tensile_from_area(O_ring_160_OD,chamber_pressure/0.8) - tensile_from_area(pintle_diameter,chamber_pressure/0.8)
    print(f"force_manifold_pressure: {force_manifold_pressure:.2f}")

    force_chamber_pressure = tensile_from_area(O_ring_160_OD,chamber_pressure)
    print(f"force_chamber_pressure: {force_chamber_pressure:.2f}")

    force_dominant = 0

    if (force_manifold_pressure > force_chamber_pressure):
        print("Manifold Pressure Dominant!")
        force_dominant = force_manifold_pressure
    elif (force_manifold_pressure < force_chamber_pressure):
        print("Chamber Pressure Dominant!")
        force_dominant = force_chamber_pressure

    force_pintle_pressure = tensile_from_area(O_ring_125_OD,chamber_pressure/0.8)
    print(f"force_pintle_pressure: {force_pintle_pressure:.2f}")


    force_injector_o_ring = tensile_from_o_ring(O_ring_160_OD,40)
    print(f"force_injector_o_ring: {force_injector_o_ring:.2f}")
    force_chamber_o_ring = tensile_from_o_ring(O_ring_160_OD,70)
    print(f"force_chamber_o_ring: {force_chamber_o_ring:.2f}")
    force_film_o_ring = tensile_from_o_ring(O_ring_155_OD,40)
    print(f"force_film_o_ring: {force_film_o_ring:.2f}")
    force_PT_o_ring = tensile_from_o_ring(O_ring_109_OD,70)
    print(f"force_PT_o_ring: {force_PT_o_ring:.2f}")
    force_main_o_rings = sum_forces({force_injector_o_ring,force_chamber_o_ring,force_film_o_ring,force_PT_o_ring}, 1)
    print(f"force_main_o_rings: {force_main_o_rings:.2f}")
    
    net_force_main = sum_forces({force_dominant,force_main_o_rings}, safety_factor)
    print(f"net_force_main: {net_force_main:.2f}")


    force_pintle_o_ring = tensile_from_o_ring(O_ring_125_OD,70)
    print(f"force_pintle_o_ring: {force_pintle_o_ring:.2f}")

    net_force_pintle = sum_forces({force_pintle_pressure,force_pintle_o_ring}, safety_factor)
    print(f"net_force_pintle: {net_force_pintle:.2f}")


    flange_diameter = diameter(ED_ratio, bolt_major_diameter_main, nut_diameter_main, chamber_diameter, chamber_wall_thickness)
    print(f"flange_diameter: {flange_diameter:.2f}")


    lower_bound_preload_main = lower_preload(bolt_minor_diameter_main,proof_stress,preload_percent,torque_variation)
    upper_bound_preload_main = upper_preload(bolt_minor_diameter_main,proof_stress,preload_percent)
    print(f"lower_bound_preload_main: {lower_bound_preload_main:.2f}")
    print(f"upper_bound_preload_main: {upper_bound_preload_main:.2f}")

    lower_bound_preload_pintle = lower_preload(bolt_minor_diameter_pintle,proof_stress,preload_percent,torque_variation)
    upper_bound_preload_pintle = upper_preload(bolt_minor_diameter_pintle,proof_stress,preload_percent)
    print(f"lower_bound_preload_pintle: {lower_bound_preload_pintle:.2f}")
    print(f"upper_bound_preload_pintle: {upper_bound_preload_pintle:.2f}")


    calculated_number_of_bolts_main = bolts(net_force_main,lower_bound_preload_main)
    print(f"calculated_number_of_bolts_main: {calculated_number_of_bolts_main:.2f}")

    actual_number_bolts_main = 15
    MOS_main = MOS(calculated_number_of_bolts_main, actual_number_bolts_main)
    print(f"actual_number_bolts_main: {actual_number_bolts_main:.2f}")
    print(f"MOS_main: {MOS_main:.2f}")


    calculated_number_of_bolts_pintle = bolts(net_force_pintle,lower_bound_preload_pintle)
    print(f"calculated_number_of_bolts_pintle: {calculated_number_of_bolts_pintle:.2f}")

    actual_number_bolts_pintle = 6
    MOS_pintle = MOS(calculated_number_of_bolts_pintle, actual_number_bolts_pintle)
    print(f"actual_number_bolts_pintle: {actual_number_bolts_pintle:.2f}")
    print(f"MOS_pintle: {MOS_pintle:.2f}")

    minimum_preload_main = net_force_main/actual_number_bolts_main
    print(f"minimum_preload_main: {minimum_preload_main:.2f}")

    minimum_preload_pintle = net_force_pintle/actual_number_bolts_pintle
    print(f"minimum_preload_pintle: {minimum_preload_pintle:.2f}")

    proof_load_main = upper_bound_preload_main/preload_percent
    print(f"proof_load_main: {proof_load_main:.2f}")

    proof_load_pintle = upper_bound_preload_pintle/preload_percent
    print(f"proof_load_pintle: {proof_load_pintle:.2f}")

