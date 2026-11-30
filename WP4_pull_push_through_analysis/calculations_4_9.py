import numpy as np
import matplotlib.pyplot as plt
# from .pull_push_through_analysis_4_8 import *


# This function takes the calculated pull through shear tau_pt as input and a safety_factor with values between a and b as input
# The output is the tau allowable
def tau_allowable(tau_pt, safety_factor):
    return tau_pt / safety_factor


# This function is the simplified derived version of equation 4.8 from the reader of WP4 .
# It returns the pull through shear load (simplified)
def simplified_tau_pt(yield_shear_stress):
    return yield_shear_stress / (3**0.5)


def A_shear_backplate(D_fi_backplate, thickness_backplate):
    return np.pi * D_fi_backplate * thickness_backplate


def A_shear_spacecraft_wall(D_fi_spacecraft_wall, thickness_spacecraft_wall):
    return np.pi * D_fi_spacecraft_wall * thickness_spacecraft_wall


def tau_backplate(F_pt_backplate, A_shear_backplate):
    return F_pt_backplate / A_shear_backplate


def tau_spacecraft_wall(F_pt_sc_wall, A_shear_spacecraft_wall):
    return F_pt_sc_wall / A_shear_spacecraft_wall


# input: [[fastener_index, F_yi_total, F_pi, F_p_Mz_i], ...]
def whatIsAbsMaxF_yi(finalList):
    max = 0
    for i in range(len(finalList)):
        temp = ((finalList[i][1]) ** 2) ** 0.5
        if temp >= max:
            max = temp
    return max


def marginOfSafety(tau_allowable, tau_pt):
    return tau_allowable / tau_pt - 1


# Returns a list like the following:
# [[tau_pt_force, tau_allowable_material, isAllowable]]
# input: [D_fi, thickness, F_pt_max, safety_factor, yield_shear_stress]
def is_tau_allowable(inputList):
    D_fi = inputList[0]
    thickness = inputList[1]
    F_pt_max = inputList[2]
    safety_factor = inputList[3]
    yield_shear_stress = inputList[4]

    isAllowable = False
    A_shear = np.pi * D_fi * thickness
    tau_pt_force = F_pt_max / A_shear
    tau_pt_material = yield_shear_stress / (3**0.5)
    tau_allowable_material = tau_pt_material / safety_factor
    if tau_allowable_material < tau_pt_force:
        isAllowable = False
    else:
        isAllowable = True
    return [[tau_pt_force, tau_allowable_material, isAllowable]]


def toString(is_tau_allowable_list):
    outputString = f"tau pull through load: {is_tau_allowable_list[0][0]} --- allowable material tau: {is_tau_allowable_list[0][1]} --- is Allowable?: {is_tau_allowable_list[0][2]}\n"
    return outputString


def minimal_thickness(
    F_pt_max, safety_factor, tension_yield_stress, inner_diameter_of_fastener
):
    tau_yield_of_material = tension_yield_stress / (3**0.5)
    return (
        F_pt_max
        * safety_factor
        / (tau_yield_of_material * np.pi * inner_diameter_of_fastener)
    )


def minimal_thickness_relation(D_inner, safety_factor, Y):
    tau_yield_of_material = Y / (3**0.5)
    return (
        (22.22 + 117.85 / (24 * 10 ** (-3) - 6 * D_inner))
        * (3**0.5)
        * safety_factor
        / (np.pi * D_inner * Y)
    )


# D_inner = 1 * 10 ** (-3)
# while D_inner <= 4.5 * 10 ** (-3):
#     print(
#         f"D_inner [mm] ({D_inner * 10**3}), Thickness [mm] : {minimal_thickness_relation(D_inner, 1.4, 530 * 10**6) * 10**3}\n"
#     )
#     D_inner = D_inner + (0.1 * 10 ** (-3))
#


def plot_minimal_thickness_relation(safety_factor, Y):
    tau_yield_of_material = Y / (3**0.5)
    x = np.linspace(0.1 / 1000, 3.5 / 1000, 100000)
    D_inner_m = x
    y = (
        (22.22 + (117.85 / (24 * 10 ** (-3) - 6 * D_inner_m)))
        * (3**0.5)
        * safety_factor
        / (np.pi * D_inner_m * Y)
    )
    plt.plot(D_inner_m * 1000, y * 1000)
    plt.ylabel("Thickness [mm]")
    plt.xlabel("D_inner [mm]")
    plt.grid(True)
    plt.show()


plot_minimal_thickness_relation(1.4, 530 * 10**6)
# input: [D_fi, thickness, F_pt_max, safety_factor, yield_shear_stress]
# input = [2 * 10 ** (-3), 4 * 10 ** (-3), 11807.22, 1.4, 530 * 10**6]
# print(toString(is_tau_allowable(input)))
# print(f"Thickness [mm]: {minimal_thickness(5.634124762 * 10**3, 1.4, 530 * 10**6, 0.5 * 10 ** (-3)) * 10**3}\n")
