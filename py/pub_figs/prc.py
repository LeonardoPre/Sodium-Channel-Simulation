import json
import brianutils
import brian2 as b2
import os
import numpy as np
import os
import matplotlib.pyplot as plt
import scipy.signal as signal
from matplotlib.offsetbox import AnchoredText
from dataclasses import dataclass
from brian2 import mV #needed for eval -> dont remove
from functools import cache

import matplotlib.ticker as ticker  # for custom ticks

# define plot parameters
# TODO: at some point we can put this in a common place for all figures of the paper
plt.rcParams.update({
    'legend.frameon': False,
    "font.size": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    'axes.titlesize': 9,
    'legend.fontsize': 8
})

# do we save the figures?
save_figs = True
main_dir = os.getcwd()
VOLTAGE_PERTURBATION = 0.05

@dataclass
class InitState:
    n: np.ndarray[float]
    h: np.ndarray[float]
    v: np.ndarray[float]
    bis: np.ndarray[float]
    t: np.ndarray[float]

    def __dict__(self):
        return {
            "n": f'{self.n[0]}',
            "h": f'{self.h[0]}',
            "v": f'{str(self.v[0]).split()[0]} * mV',
            "bis": f'{self.bis[0]}'
        }
    
    def time(self):
        return self.t

def load_json(model_name):
    path = f"../../cfg/wang/{model_name}.json" 

    # to save results from auto
    output_dir_auto = "output/auto/cressmann/hopf"
    os.makedirs(output_dir_auto, exist_ok=True)

    # load model
    with open(path, "r") as mp:
        model = json.load(mp)

    # parameters
    params = model['parameters']
    functions = model['functions']
    param_names = list(params.keys())

    # initial conditions
    inits_1 = model['init_states']

    # equations
    eqs = brianutils.load_model(model, param_names)

    return eqs, params, functions, inits_1

def perturb(v, perturb, inits):
    """perturb the initial value of v"""
    v = eval(inits["v"])
    v = v + perturb*b2.mV
    return str(v).split("mV")[0]+"*mV"

def run(inits, params, eqs, time=1, perturbation=None):
    """run a brian simulation"""
    b2.defaultclock.dt = 0.001*b2.ms  # time step for the numerical solver

    if perturbation is not None:
        inits["v"] = perturb(inits["v"], perturbation, inits=inits)
    my_neuron = b2.NeuronGroup(1, eqs, method="rk4")  # define neuron group
    my_neuron.set_states(inits)  # set initial conditions
    my_neuron.set_states(params)  # set parameter values
    state_monitor = b2.StateMonitor(my_neuron, ["n", "h", "v", "bis"], record=True) # define the state monitor

    network = b2.Network() 
    network.add(my_neuron, state_monitor)
    network.run(time*b2.second)  # run the simulation

    return state_monitor.get_states()

# initial conditions in the good format
def parse_inits(inits_l):
    inits_l[0] = str(inits_l[0]) + "*mV"
    return dict(zip(["v", "n", "h", "bis"], list(map(str, inits_l))))

def get_peaks(solution):
    # find peaks in the voltage trace (spike times)
    peaks = signal.find_peaks(np.array(solution['v']/b2.mV).flatten(), height=0)
    
    return peaks

def get_equidistant_numbers(lst, n):
    if n <= 0:
        return []
    if n == 1:
        return [lst[0]]
    step = len(lst) // (n - 1)
    return [lst[i * step] for i in range(n)]

from dataclasses import dataclass


def create_init_states(peaks, solution):
    # indexes of the last two peaks
    i_peak_1 = peaks[0][-2]
    i_peak_2 = peaks[0][-1]

    #print(i_peak_1, i_peak_2)
    i_timestamps = [i for i in range(i_peak_1, i_peak_2+1)]
    inds = get_equidistant_numbers(i_timestamps, 80) 

    init_states = []

    # get initial for the different times along the limit cycle
    for ind in inds:
        init_states.append(InitState(n=solution['n'][ind], h=solution['h'][ind], v=solution['v'][ind], bis=solution['bis'][ind], t=solution['t'][ind]- solution['t'][i_peak_1]))

    #print(init_states)

    return init_states

# compute the phase response curve
def prc(init_states, solution, peaks, params, eqs):
    phase_resets = []
    timestamps =[] 
    solutions = []

    # indexes of the last two peaks
    i_peak_1 = peaks[0][-2]
    i_peak_2 = peaks[0][-1]
    T = solution['t'][i_peak_2] - solution['t'][i_peak_1]  # period
    #print(f"Period T={T}")

    #fig, ax = plt.subplots(1, 1, figsize=(10, 5))
    for idx, init_state in enumerate(init_states):
        t_1 = init_state.time() # perturbation time
        solution = run(init_state.__dict__(), params, eqs, time=0.1, perturbation=VOLTAGE_PERTURBATION)  # time in second (0.1s=100ms)
        first_peak = signal.find_peaks(np.array(solution['v']/b2.mV).flatten(), height=0)[0][0] 
        t_2 = solution['t'][first_peak]
        phase_reset = (T-t_1-t_2)/T  # sanity check: should be equal to 0 when the voltage perturbation is zero
        solutions.append(solution)
        phase_resets.append(phase_reset)
        timestamps.append(t_1)    

        if idx==40:  # an example, to see what is happening
            #print(f"t_1: {t_1}")
            #print(f"t_2: {t_2}")
            #print(f"phase_reset: {phase_reset}")
            #print(f"phase_reset, not scaled by T: {phase_reset*T}")

            #ax.plot(solution['t']/b2.ms, solution['v']/b2.mV, alpha=0.9, label="perturbed")

            solution_unperturbed = run(init_state.__dict__(), params, eqs, time=0.1, perturbation=0)
            #ax.plot(solution_unperturbed['t']/b2.ms, solution_unperturbed['v']/b2.mV, alpha=0.9, label="non-perturbed")
            #ax.legend()
            #ax.set_xlabel("Time (ms)")
    
    return phase_resets, timestamps, solutions, T

def custom_formatter(y, pos):
    if y == 0:
        return '0'
    elif round(1/y) == 1:
        return 'T'
    else:
        return f'T/{round(1/y)}'  

def plot_prc(ax, phase_resets, timestamps, T): 
    # ax.plot(timestamps/T, phase_resets, marker='o', c = "black", markersize=5)
    ax.plot(timestamps/T, [phase_reset/VOLTAGE_PERTURBATION for phase_reset in phase_resets], c="black")  # divide by voltage perturbation to get infinitesimal PRC (iPRC)
    ax.axhline(y=0, color='gray', linestyle='--', linewidth=1)  # show y=0
    # ax.yaxis.set_major_formatter(ticker.FuncFormatter(custom_formatter))
    # ax.xaxis.set_major_formatter(ticker.FuncFormatter(custom_formatter))
    # ax.set_yticks([1/4, 1/8, 0])
    # ax.tick_params(axis='both', which='major')
    # print(T)
    # print(phase_resets)
    # print(timestamps)   

# @cache
def plot_main(axes):
    eqs_wt, params_wt, functions_wt, inits_wt = load_json("wang_buzsaki_hu")
    eqs_mut, params_mut, functions_mut, inits_mut = load_json("wang_buzsaki_hu_mut")

    # no mutation
    params_wt["I_app"] = '1.374 * uA/cm**2'

    #mutation
    params_mut["I_app"] = '0.756 * uA/cm**2'

    inits_wt = parse_inits([-55.310143081, 0.86092871315, 0.53495279228, 0.047191292396])  
    inits_mut = parse_inits([-83.14651055, 0.37098607036, 0.8827353868, 0.098729411359])
    #print(inits_wt)
    #print(inits_wt)

    # run the simulation in each case (WT and mutation)
    solution_wt = run(inits_wt, params_wt, eqs_wt)
    solution_mut = run(inits_mut, params_mut, eqs_mut)



    peaks_wt = get_peaks(solution_wt)
    peaks_mut = get_peaks(solution_mut)

    init_states_wt = create_init_states(peaks_wt, solution_wt)
    init_states_mut = create_init_states(peaks_mut, solution_mut)

    #print("\n Wild type case")
    prc_wt, timestamps_wt, solutions_wt, T_wt = prc(init_states_wt, solution_wt, peaks_wt, params_wt, eqs_wt)  # PRC, WT case
    #print("\n Mutation case")
    prc_mut, timestamps_mut, solutions_mut, T_mut = prc(init_states_mut, solution_mut, peaks_mut, params_mut, eqs_mut)  # PRC, mutation case


    for ax in axes:
        ax.set_xlabel("phase")

        # # Add subcaption A and B
        # anchored_text_A = AnchoredText("A", loc="upper left", frameon=False, pad=0.4, borderpad=0.5)
        # anchored_text_B = AnchoredText("B", loc="upper left", frameon=False, pad=0.4, borderpad=0.5)
        # axes[0].add_artist(anchored_text_A)
        # axes[1].add_artist(anchored_text_B)
    axes[0].set_ylabel(r"iPRC ($\rm mV^{-1}$)")
    axes[0].set_xlim([0, 1])    
    axes[1].set_xticks(np.arange(0, 1.5, 0.5))
    for ax in axes:
        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)

    plot_prc(axes[0], prc_wt, timestamps_wt, T_wt)
    plot_prc(axes[1], prc_mut, timestamps_mut, T_mut)
    # axes[0].set_title(r"Wild type ($\lambda = 0$)")
    # axes[1].set_title(r"Mutation ($\lambda = 1$)")
