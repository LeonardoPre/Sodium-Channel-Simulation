import json
import brianutils
import brian2 as b2
import os
import pickle
import numpy as np
import copy
import seaborn as sns
import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import scipy.signal as signal
from dataclasses import dataclass
from brian2 import mV

FIG_DIR = "../figs/prc"
LOG = "../figs/prc/prc.log"

@dataclass
class InitState:
    n: float
    h: float
    v: float
    bis: float
    t: float

    def __dict__(self):
        return {
            "n": f'{self.n}',
            "h": f'{self.h}',
            "v": f'{str(self.v).split()[0]} * mV',
            "bis": f'{self.bis}'
        }
    
    def time(self):
        return self.t

def get_equidistant_numbers(lst, n):
    if n <= 0:
        return []
    if n == 1:
        return [lst[0]]
    step = len(lst) // (n - 1)
    return [lst[i * step] for i in range(n)]

def perturb(v, perturb, inits):
    """Perturb the initial value of v"""
    v = eval(inits["v"])
    v = v + perturb * mV
    return str(v).split("mV")[0] + "*mV"

def run(inits, eqs, params, time=1, perturbation=None):
    b2.defaultclock.dt = 0.001 * b2.ms  # time step for the numerical solver

    if perturbation is not None:
        inits["v"] = perturb(inits["v"], perturbation, inits=inits)
    my_neuron = b2.NeuronGroup(1, eqs, method="rk4")  # define neuron group
    my_neuron.set_states(inits)  # set initial conditions
    my_neuron.set_states(params)  # set parameter values
    state_monitor = b2.StateMonitor(my_neuron, ["n", "h", "v", "bis"], record=True)  # define the state monitor

    network = b2.Network()
    network.add(my_neuron, state_monitor)
    network.run(time * b2.second)  # run the simulation

    return state_monitor.get_states()

def log_error(message, i_app, perturbation):
    with open(LOG, "a") as f:
        f.write(f"Error: {message}\n")
        f.write(f"I_app: {i_app}\n")
        f.write(f"Perturbation: {perturbation}\n")
        f.write("\n\n")

def plot_voltage_trace(solution, i_app, perturbation, peaks):
    fig, ax = plt.subplots(1, 1, figsize=(10, 5))
    ax.plot(solution['t'] / b2.ms, solution['v'] / b2.mV, alpha=0.9)
    ax.set_xlim(0, 100)
    ax.set_ylabel("V (mV)")

    # Add red vertical lines at each peak
    for peak in peaks:
        ax.axvline(x=solution['t'][peak] / b2.ms, color='red', linestyle='--')
    fig.savefig(os.path.join(FIG_DIR, f"voltage_trace_{i_app.split(' ')[0]}_{perturbation}.png"))

def plot_phase_reset(solutions, timestamps, phase_resets, perturbation, i_app):
    fig, ax = plt.subplots(1, 1, figsize=(10, 5))
    ax.plot(solutions[0]['t'] / b2.ms, solutions[0]['v'] / b2.mV, color="black", alpha=0.9)
    ax.set_xlim(0, 80)
    colors = sns.color_palette("viridis", 3)
    for i, c in zip(range(10, len(solutions), 10), colors):
        solution_2 = copy.copy(solutions[i])  # Copy the solution at index 10
        solution_2['t'] = solution_2['t'] + timestamps[i]
        ax.plot(solution_2['t'] / b2.ms, solution_2['v'] / b2.mV, linestyle="dashed", color=c, alpha=0.9)
        line = ax.axvline(x=timestamps[i] / b2.ms, linestyle='-', linewidth=3, color=c, ymin=0, ymax=0.05)
        line.set_path_effects([path_effects.Stroke(linewidth=5, foreground='black'), path_effects.Normal()])
    fig.savefig(f"../figs/prc/prc_lm_{perturbation}_{i_app.split(' ')[0]}.png")

    fig, ax = plt.subplots(1, 1, figsize=(10, 5))
    ax.plot(timestamps, phase_resets, marker='o')
    ax.plot(timestamps, phase_resets)
    ax.set_xlabel("Time (ms)")
    ax.set_ylabel("Phase Reset (ms)")
    fig.savefig(f"../figs/prc/prc_{perturbation}_{i_app.split(' ')[0]}.png")

def main():
    # Initialize log file
    with open(LOG, "w") as f:
        f.write("")

    # Load model
    model_name = "wang_buzsaki_hu_mut"
    path = f"../cfg/wang/{model_name}.json"
    with open(path, "r") as mp:
        model = json.load(mp)

    # Parameters
    params = model['parameters']
    functions = model['functions']
    param_names = list(params.keys())
    print(param_names)

    # Initial conditions
    inits_1 = model['init_states']
    eqs = brianutils.load_model(model, param_names)

    params["I_app"] = '1.375 * uA/cm**2'
    I_apps = [f"{x} * uA/cm**2" for x in np.arange(1.35, 1.5, 0.005)]
    perturbations = list(np.arange(1, 2.4, 0.1))

    for i_app in I_apps:
        for perturbation in perturbations:
            perturbation = round(perturbation, 2)
            print(f"Running I_app: {i_app} Perturbation: {perturbation}")
            params["I_app"] = i_app
            solution = run(inits_1, eqs, params)
            peaks = signal.find_peaks(np.array(solution['v'] / b2.mV).flatten(), height=0)[0]
            if len(peaks) < 2:
                log_error("Not enough peaks", i_app, perturbation)
                continue

            plot_voltage_trace(solution, i_app, perturbation, peaks)

            i_peak_1 = peaks[-2]
            i_peak_2 = peaks[-1]
            i_timestamps = [i for i in range(i_peak_1, i_peak_2 + 1)]
            inds = get_equidistant_numbers(i_timestamps, 40)

            init_states = [InitState(n=solution['n'][ind][0], h=solution['h'][ind][0], v=solution['v'][ind][0], bis=solution['bis'][ind][0], t=solution['t'][ind] - solution['t'][i_peak_1]) for ind in inds]

            phase_resets = []
            try:
                timestamps = []
                solutions = []
                fig, ax = plt.subplots(1, 1, figsize=(10, 5))
                for init_state in init_states:
                    t_1 = init_state.time()
                    solution = run(init_state.__dict__(), eqs, params, time=0.1, perturbation=perturbation)
                    ax.plot(solution['t'] / b2.ms, solution['v'] / b2.mV, alpha=0.9)
                    ax.set_xlim(0, 20)
                    peak = signal.find_peaks(np.array(solution['v'] / b2.mV).flatten(), height=0)[0][0]
                    t_2 = solution['t'][peak]
                    phase_reset = t_2 - t_1
                    solutions.append(solution)
                    phase_resets.append(phase_reset)
                    timestamps.append(t_1)
            except Exception as e:
                with open(LOG, "a") as f:
                    f.write(f"Error: {e}\n")
                    f.write(f"Timestamps: {timestamps}\n")
                    f.write(f"Phase Resets: {phase_resets}\n")
                    f.write(f"Initial States: {init_states}\n")
                    f.write(f"Solution: {solutions}\n")
                    f.write("\n\n")
                continue

            plot_phase_reset(solutions, timestamps, phase_resets, perturbation, params["I_app"])

if __name__ == "__main__":
    main()