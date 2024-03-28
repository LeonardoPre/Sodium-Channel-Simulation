import json
import brianutils
import brian2 as b2
import os
import matplotlib.pyplot as plt
import autoutils
import auto
import pickle
import numpy as np
import os
import re

from scipy.signal import find_peaks
from utils import auto_helper
from contextlib import contextmanager
from json_auto_helper import generic_neuron_from_json, get_expressions_and_ss


@contextmanager
def temp_chdir(where):
    old = os.getcwd()
    try:
        os.chdir(where)
        yield
    finally:
        os.chdir(old)

def na_entry_ratio(solution, x_limits: tuple[float, float] = (5.6*10**-3, 8.25*10**-3), path = None, xticks = None, y_limits = None ):
    plt.rcParams['text.usetex'] = True
    x = np.array(solution["t"])
    y = np.array(solution["I_Na"].flatten())
    v = np.array(solution["v"].flatten())

    # Get the indices corresponding to the x limits
    start_index = np.where(x >= x_limits[0])[0][0]
    end_index = np.where(x <= x_limits[1])[0][-1]

    # Get the subset of x and y values within the x limits
    x_subset = x[start_index:end_index+1]
    y_subset = y[start_index:end_index+1]
    v_subset = v[start_index:end_index+1]
    fig,axes = plt.subplots(2,1, sharex=True, figsize=(9, 9))
    ax = axes[0]
    ax.plot(x_subset, v_subset)
    ax.tick_params(axis='both', which='major', labelsize=8)
    
    peaks, _ = find_peaks(v_subset)
    max_peak = np.argmax(v_subset)
    for peak in peaks:
        if peak <= max_peak:
            ax.axvline(x_subset[peak], color='red', linestyle='--') #vertical line at each local maximum
    ax = axes[1]
    ax.plot(x_subset, y_subset)
    ax.tick_params(axis='both', which='major', labelsize=8)
    if y_limits:
        ax.set_ylim(y_limits)
    ax.fill_between(x_subset, y_subset,color='lime', alpha = 0.5, interpolate=True)
    ax.plot(x_subset[:np.argmax(v_subset)], y_subset[:np.argmax(v_subset)])
    ax.fill_between(x_subset[:np.argmax(v_subset)], y_subset[:np.argmax(v_subset)], color='lightcoral', interpolate=True)
    # Calculate the integral using the trapezoidal rule
    if xticks:
        ax.set_xticks(xticks)
    if path:
        fig.savefig(path)
    #ax.tick_params(axis='both', which='minor', labelsize=6)
    integral = np.trapz(y_subset, x_subset)
    integral_until_peak = np.trapz(y_subset[:np.argmax(v_subset)], x_subset[:np.argmax(v_subset)])
    print(integral, integral_until_peak)
    return round(integral/integral_until_peak, 2)

def charge_seperation(solution, x_limits, path = None, xticks = None, y_limits = None, labelsize = 12):
    plt.rcParams['text.usetex'] = True
    unit_i_na = solution["I_Na"].get_best_unit()
    unit_v = solution["v"].get_best_unit()
    t = np.array(solution["t"])
    i_na = np.array(solution["I_Na"].flatten())
    i_k = np.array(solution["I_K"].flatten())
    i_k = i_k * -1
    start_index = np.where(t >= x_limits[0])[0][0]
    end_index = np.where(t <= x_limits[1])[0][-1]
    # Get the subset of x and y values within the x limits
    t_subset = t[start_index:end_index+1]
    i_na_subset = i_na[start_index:end_index+1]
    i_k_subset = i_k[start_index:end_index+1]

    shared = np.maximum(i_na_subset, i_k_subset)
    area_na = np.trapz(i_na_subset, t_subset)
    fig, ax = plt.subplots()
    ax.tick_params(axis='both', which='major', labelsize=labelsize)
    ax.plot(t_subset, i_na_subset)
    ax.plot(t_subset, i_k_subset)
    ax.set_xlabel("Time (ms)", fontsize=labelsize)
    ax.set_ylabel(r"Na current ($\frac{\mu A}{cm^2})$ ", fontsize=labelsize)
    if xticks:  
        ax.set_xticks(xticks)
    if y_limits:
        ax.set_ylim(y_limits)
    ax.fill_between(t_subset, i_na_subset, color='lime', alpha = 0.5, interpolate=True)
    ax.fill_between(t_subset, shared, color='lightcoral', interpolate=True)
    if path:
        fig.savefig(path)

    shared_area = np.trapz(shared, t_subset)
    area_non_overlap = area_na - shared_area
    return round(area_non_overlap/area_na, 2)


def _dist(a, b):
    return np.linalg.norm(a-b)

def na_charge_to_min(solution, x_limits, path = None, coords: tuple[float, float] = (0.0, 0.0),
                      font_size = 8,
                      labelsize = 12,
                      xticks = None,
                      ylimits = None):
    plt.rcParams['text.usetex'] = True
    unit_i_na = solution["I_Na"].get_best_unit()
    unit_v = solution["v"].get_best_unit()

    t = np.array(solution["t"]/b2.ms)
    i_na = np.array((solution["I_Na"]/(b2.uA/b2.cm2)).flatten())
    v = np.array(solution["v"]/b2.mV.flatten())

    start_index = np.where(t >= x_limits[0])[0][0]
    end_index = np.where(t <= x_limits[1])[0][-1]
    t_subset = t[start_index:end_index+1]
    i_na_subset = i_na[start_index:end_index+1]
    v_subset = v[start_index:end_index+1]
    integral = np.trapz(i_na_subset, t_subset)
    max_v = np.max(v_subset)
    min_v = np.min(v_subset)
    C_m = 0.9 
    fig, ax = plt.subplots()
    #ax.plot(t_subset, v_subset)
    ax.plot(t_subset, i_na_subset)
    ax.tick_params(axis='both', which='major', labelsize=labelsize)
    ax.set_xlabel("Time (ms)", fontsize=labelsize)
    ax.set_ylabel(r"Na current ($\frac{\mu A}{cm^2} $ ", fontsize=labelsize)
    if xticks:
        ax.set_xticks(xticks)
    if ylimits:
        ax.set_ylim(ylimits)
    ax.fill_between(t_subset, i_na_subset, color='cyan', alpha = 0.5, interpolate=True)
    x, y = coords
    ax.text(x, y, round(abs(integral/(_dist(max_v,min_v)* C_m)), 3), fontsize=font_size)

    if path:
        fig.savefig(path)
    return abs(integral/(_dist(max_v,min_v)* C_m))


def h_inf_wt(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_h = 2.9**(temp_diff/(10*b2.kelvin))
    beta_h = 4.827/b2.ms/(b2.exp(-(v_shifted+18.646*b2.mV)/(12.452*b2.mV))-1)*q_h
    alpha_h = 0.00105/b2.ms*b2.exp(-v_shifted/(20*b2.mV))*q_h
    return alpha_h/(alpha_h + beta_h)
    
def h_inf_mut(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_h = 2.9**(temp_diff/(10*b2.kelvin))
    beta_h = 4.827/b2.ms/(b2.exp(-(v_shifted+18.646*b2.mV)/(12.452*b2.mV))-1)*q_h
    alpha_h = 0.00105/b2.ms*b2.exp(-(v_shifted - 30* b2.mV)/(20*b2.mV))*q_h
    return alpha_h/(alpha_h + beta_h) * 0.9 + 0.1

def m_inf_wt(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_m = 2.2**(temp_diff/(10*b2.kelvin))
    beta_m = 0.1133/b2.ms*(v_shifted+30.253*b2.mV)/(np.exp((v_shifted+30.253*b2.mV)/(2.848*b2.mV))-1)*q_m
    alpha_m = 0.2567/b2.ms*(-(v_shifted+60.84*b2.mV))/(np.exp(-(v_shifted+60.84*b2.mV)/(9.722*b2.mV))-1)*q_m
    return alpha_m/(alpha_m+beta_m)

def m_inf_mut(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_m = 2.2**(temp_diff/(10*b2.kelvin))
    beta_m = 0.1133/b2.ms*(v_shifted+30.253*b2.mV)/(np.exp((v_shifted+30.253*b2.mV)/(2.848*b2.mV))-1)*q_m
    alpha_m = 0.2567/b2.ms*(-(v_shifted+80.84*b2.mV))/(np.exp(-(v_shifted+80.84*b2.mV)/(9.722*b2.mV))-1)*q_m
    return alpha_m/(alpha_m+beta_m)

def create_autofiles(json_path, bif_par: str, auto_dir, params_bif):
    neuron_snap = generic_neuron_from_json(json_path, strIapp=bif_par)
    print(neuron_snap)
    params_auto_bif = {bif_par: float(re.findall(r"[-+]?\d*\.\d+|[-+]?\d+", params_bif[bif_par])[0])}  # bifurcation parameters for auto (without physical units)
    print(params_auto_bif)
    # extract information useful to create auto files (variable names, right hand side of differential equation, ...)
    var, rhs, spike_criterion, jac, inits_for_auto = get_expressions_and_ss(neuron_snap, params_bif, params_auto_bif, bif_par)
    with temp_chdir(auto_dir):
        unames, parnames = autoutils.writeFP(f"wang_{bif_par}", bifpar=params_auto_bif, rhs=rhs, var=var, bc=[], ic=[])
    return unames, parnames, inits_for_auto, params_auto_bif

def run_auto(bif_par, output_dir_auto, model = "wang", model_path = "../cfg/wang_buzsaki_hu.json", bif_par_val: str = "0.0 * uA / (cm ** 2)") -> tuple[str, str, str]:
    unames, parnames, inits_for_auto, params_auto_bif = create_autofiles(model_path, bif_par, output_dir_auto, {bif_par: bif_par_val})
    
    fname_eq_fwd = f'{model}_branch_eq_fwd'
    fname_eq_bwd = f'{model}_branch_eq_bwd'
    fname_lc = f'{model}_branch_lc'

    with temp_chdir(output_dir_auto):
        print("forward\n")
        branch_eq_fwd = auto.run(inits_for_auto, PAR = params_auto_bif,
                                e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
                                ICP=[bif_par],
                                ILP=1,
                                NMX=10000,
                                NPR=1000)
        auto.sv(branch_eq_fwd, fname_eq_fwd)
        print("\n")
        print("backward\n")
        branch_eq_bwd = auto.run(inits_for_auto, PAR = params_auto_bif,
                                e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
                                DS="-",
                                ICP=[bif_par],
                                ILP=1,
                                NMX=10000,
                                NPR=100,
                                UZSTOP={1: 0})
        auto.sv(branch_eq_bwd, fname_eq_bwd)
        print("\nLimit cycles\n")
        #branch of limit cycles: start from the Hopf bifurcation
        #important AUTO parameters here are: IRS, ICP, IPS and IPLT."K_i": "158.0 * mM - Na_i",
        branch_lc = auto.run(s=f'{model}_branch_eq_fwd', IRS='HB2',
                            e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
                            ICP=[bif_par, 'period'], IPS=2, IPLT=-1, 
                            NTST=300, DS=0.1,
                            ILP=1,
                            NMX=10000, 
                            NPR=1000, STOP="LP23")

        auto.sv(branch_lc, fname_lc)
        return fname_eq_fwd, fname_eq_bwd, fname_lc