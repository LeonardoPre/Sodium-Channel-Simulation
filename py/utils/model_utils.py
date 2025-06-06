import json
import brianutils
import brian2 as b2
import os
import matplotlib.pyplot as plt
# import autoutils
# import auto
import pickle
import numpy as np
import os
import re
import seaborn as sns

from scipy.signal import find_peaks
# from utils import auto_helper
from contextlib import contextmanager
# from json_auto_helper import generic_neuron_from_json, get_expressions_and_ss

plt.rcParams.update({
    'legend.frameon': False})


@contextmanager
def temp_chdir(where):
    old = os.getcwd()
    try:
        os.chdir(where)
        yield
    finally:
        os.chdir(old)


class Metrics:

    def __init__(self, solution, mutation: bool = False, labelsize=14, ticksize=10, titlesize=16, legendsize=10, path: str | None = None,
                 figsize=(9, 9)):
        self.solution = solution
        self.mutation = mutation
        # sizes
        self.ticksize = ticksize
        self.labelsize = labelsize
        self.titlesize = titlesize
        self.legendsize = legendsize
        self.color_scheme = sns.color_palette("viridis", 5)
        self.figsize = (9, 9)

        self.path = path

        # let matplotlib use TeX
        # plt.rcParams['text.usetex'] = True

    def _save_fig(self, fig, filename):
        if self.mutation:
            fig.savefig(os.path.join(
                self.path, f"{filename}_mut.png"), bbox_inches='tight')
        else:
            fig.savefig(os.path.join(
                self.path, f"{filename}_no_mut.png"), bbox_inches='tight')

    def io_integral(self, fig=None, ax=None, x_limits: tuple[float, float] = (5.6*10**-3, 8.25*10**-3), xticks=None, yticks=None,
                    y_limits=None, set_labels=True):
        unit = (b2.uA/b2.cm2)
        I_Na = np.array((self.solution["I_Na"]/unit).flatten())
        I_K = np.array((self.solution["I_K"]/unit).flatten())
        x = np.array(self.solution["t"]/b2.second)

        # Get the indices corresponding to the x limits
        start_index = np.where(x >= x_limits[0])[0][0]
        end_index = np.where(x <= x_limits[1])[0][-1]

        if ax is None or fig is None:
            fig, ax = plt.subplots()

        ax.plot(x, I_Na, c=self.color_scheme[0])
        ax.tick_params(axis='both', which='major', labelsize=self.ticksize)
        if set_labels:
            ax.set_xlabel("Time (ms)", fontsize=self.labelsize)
            ax.set_ylabel(
                r"current ($\frac{{\mu A}}{{cm^2}}$)", fontsize=self.labelsize)
        ax.set_xlim(x_limits)
        ax.fill_between(x, I_Na, color=self.color_scheme[0], alpha=0.5)
        ax.plot(x, I_K, c=self.color_scheme[3])
        ax.fill_between(x, I_K, color=self.color_scheme[3], alpha=0.5)

        if xticks is not None:
            ax.set_xticks(xticks)

        if yticks is not None:
            ax.set_yticks(yticks)

        if self.path:
            self._save_fig(fig, "io_integral")

        # Get the subset of x and y values within the x limits
        x_subset = x[start_index:end_index+1]
        I_K_subset = I_K[start_index:end_index+1]
        I_Na_subset = I_Na[start_index:end_index+1]

        # ax.tick_params(axis='both', which='minor', labelsize=6)
        return np.trapz(I_K_subset, x_subset), np.trapz(I_Na_subset, x_subset)

    def na_entry_ratio(self, axes: None | tuple[plt.Axes, plt.Axes] = None, fig=None, x_limits: tuple[float, float] = (5.6*10**-3, 8.25*10**-3),
                       xticks=None, yticks=None, y_limits=None, set_labels=True):
        x = np.array(self.solution["t"])
        y = np.array(self.solution["I_Na"].flatten())
        v = np.array(self.solution["v"].flatten()/b2.mV)

        # Get the indices corresponding to the x limits
        start_index = np.where(x >= x_limits[0])[0][0]
        end_index = np.where(x <= x_limits[1])[0][-1]

        # Get the subset of x and y values within the x limits
        x_subset = x[start_index:end_index+1]
        y_subset = y[start_index:end_index+1]
        v_subset = v[start_index:end_index+1]

        if axes is None or fig is None:
            fig, axes = plt.subplots(2, 1, sharex=True, figsize=(9, 9))

        # set the tick attributes
        for ax in axes:
            ax.tick_params(axis='both', which='major', labelsize=self.ticksize)

        ax = axes[0]
        ax.plot(x_subset, v_subset, color="black")

        peaks, _ = find_peaks(v_subset)
        max_peak = np.argmax(v_subset)

        for peak in peaks:
            if peak <= max_peak:
                # vertical line at each local maximum
                ax.axvline(x_subset[peak], color="red", linestyle='--')

        ax.set_yticks(np.arange(-80, 40, 40))
        ax = axes[1]
        ax.plot(x_subset, y_subset, color="black", linewidth=1)

        ax.fill_between(x_subset, y_subset,
                        color=self.color_scheme[0], alpha=0.5, interpolate=True)
        ax.plot(x_subset[:np.argmax(v_subset)], y_subset[:np.argmax(
            v_subset)], color="black", linewidth=1)
        ax.fill_between(x_subset[:np.argmax(v_subset)], y_subset[:np.argmax(
            v_subset)], color=self.color_scheme[3], interpolate=True, alpha=0.5)

        # set the y and x axis
        if set_labels:
            axes[0].set_ylabel(r"Voltage ($mV$)", fontsize=self.labelsize)
            axes[1].set_ylabel(
                r"Na current ($\frac{\mu A}{cm^2})$ ", fontsize=self.labelsize)
            axes[1].set_xlabel(r"Time $(ms)$", fontsize=self.labelsize)

        if xticks is not None:
            ax.set_xticks(xticks)

        if y_limits:
            ax.set_ylim(y_limits)

        if self.path:
            self._save_fig(fig, "na_entry_ratio")
            if self.mutation:
                print("Figure has been saved in: ", self.path +
                      "na_entry_ratio" + "_mut" + ".png")
            else:
                print("Figure has been saved in: ", self.path +
                      "na_entry_ratio" + "_no_mut" + ".png")
        # ax.tick_params(axis='both', which='minor', labelsize=6)
        integral = np.trapz(y_subset, x_subset)
        integral_until_peak = np.trapz(
            y_subset[:np.argmax(v_subset)], x_subset[:np.argmax(v_subset)])
        print(integral, integral_until_peak)
        return round(integral/integral_until_peak, 2)

    def charge_seperation(self, x_limits, ax=None, fig=None, xticks=None, y_limits=None, yticks=None):
        # plt.rcParams['text.usetex'] = True
        t = np.array(self.solution["t"])
        i_na = np.array(self.solution["I_Na"].flatten())
        i_k = np.array(self.solution["I_K"].flatten())
        i_k = i_k * -1
        start_index = np.where(t >= x_limits[0])[0][0]
        end_index = np.where(t <= x_limits[1])[0][-1]
        # Get the subset of x and y values within the x limits
        t_subset = t[start_index:end_index+1]
        i_na_subset = i_na[start_index:end_index+1]
        i_k_subset = i_k[start_index:end_index+1]

        shared = np.maximum(i_na_subset, i_k_subset)
        area_na = np.trapz(i_na_subset, t_subset)

        if ax is None or fig is None:
            fig, ax = plt.subplots()

        ax.tick_params(axis='both', which='major', labelsize=self.ticksize)
        ax.plot(t_subset, i_na_subset)
        ax.plot(t_subset, i_k_subset)
        ax.set_xlabel("Time (ms)", fontsize=self.labelsize)
        ax.set_ylabel(
            r"Na current ($\frac{\mu A}{cm^2})$ ", fontsize=self.labelsize)

        ax.fill_between(t_subset, i_na_subset, color='lime',
                        alpha=0.5, interpolate=True)
        ax.fill_between(t_subset, shared, color='lightcoral', interpolate=True)
        # optional Arguments
        if xticks is not None:
            ax.set_xticks(xticks)

        if yticks is not None:
            ax.set_yticks(yticks)

        if y_limits:
            ax.set_ylim(y_limits)

        if self.path:
            self._save_fig(fig, "charge_seperation")

        shared_area = np.trapz(shared, t_subset)
        area_non_overlap = area_na - shared_area
        # return round(area_non_overlap/area_na, 2)
        return area_non_overlap/area_na, 2

    @staticmethod
    def _dist(a, b):
        return np.linalg.norm(a-b)

    def na_charge_to_min(self, x_limits, fig=None, ax=None, coords: tuple[float, float] = (0.0, 0.0), xticks=None, ylimits=None, yticks=None):

        t = np.array(self.solution["t"]/b2.ms)
        i_na = np.array((self.solution["I_Na"]/(b2.uA/b2.cm2)).flatten())
        v = np.array(self.solution["v"]/b2.mV.flatten())

        start_index = np.where(t >= x_limits[0])[0][0]
        end_index = np.where(t <= x_limits[1])[0][-1]
        t_subset = t[start_index:end_index+1]
        i_na_subset = i_na[start_index:end_index+1]
        v_subset = v[start_index:end_index+1]
        integral = np.trapz(i_na_subset, t_subset)
        max_v = np.max(v_subset)
        min_v = np.min(v_subset)
        C_m = 0.9

        if ax is None or fig is None:
            fig, ax = plt.subplots()

        # ax.plot(t_subset, v_subset)
        ax.plot(t_subset, i_na_subset)
        ax.tick_params(axis='both', which='major', labelsize=self.ticksize)
        ax.set_xlabel("Time (ms)", fontsize=self.labelsize)
        ax.set_ylabel(
            r"Na current ($\frac{\mu A}{cm^2}) $ ", fontsize=self.labelsize)

        ax.fill_between(t_subset, i_na_subset, color='cyan',
                        alpha=0.5, interpolate=True)
        x, y = coords
        ax.text(x, y, round(
            abs(integral/(self._dist(max_v, min_v) * C_m)), 3), fontsize=self.labelsize)

        if xticks:
            ax.set_xticks(xticks)

        if yticks is not None:
            ax.set_yticks(yticks)

        if ylimits:
            ax.set_ylim(ylimits)

        if self.path:
            self._save_fig(fig, "na_charge_to_min")

        return abs(integral/(self._dist(max_v, min_v) * C_m))


def tau_h_wt(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_h = 2.9**(temp_diff/(10*b2.kelvin))
    beta_h = 4.827/b2.ms / \
        (b2.exp(-(v_shifted+18.646*b2.mV)/(12.452*b2.mV))-1)*q_h
    alpha_h = 0.00105/b2.ms*b2.exp(-v_shifted/(20*b2.mV))*q_h
    return 1/(alpha_h + beta_h)


def tau_h_mut(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_h = 2.9**(temp_diff/(10*b2.kelvin))
    alpha_h = 0.00105/b2.ms*b2.exp(-(v_shifted-10*b2.mV)/(20*b2.mV))*q_h
    beta_h = 4.827/b2.ms / \
        (b2.exp(-(v_shifted-10*b2.mV+18.646*b2.mV)/(12.452*b2.mV))+1)*q_h
    return 1/(alpha_h + beta_h)


def h_inf_wt(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_h = 2.9**(temp_diff/(10*b2.kelvin))
    beta_h = 4.827/b2.ms / \
        (b2.exp(-(v_shifted+18.646*b2.mV)/(12.452*b2.mV))-1)*q_h
    alpha_h = 0.00105/b2.ms*b2.exp(-v_shifted/(20*b2.mV))*q_h
    return alpha_h/(alpha_h + beta_h)


def h_inf_mut(v, mut_val: float = None):
    if mut_val is None:
        mut_val = 1
    elif mut_val < 0 or mut_val > 1:
        raise ValueError("Mutation value must be between 0 and 1")
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_h = 2.9**(temp_diff/(10*b2.kelvin))
    alpha_h = 0.00105/b2.ms * \
        b2.exp(-(v_shifted-10*mut_val*b2.mV)/(20*b2.mV))*q_h
    beta_h = 4.827/b2.ms / \
        (b2.exp(-(v_shifted-10*mut_val*b2.mV+18.646*b2.mV)/(12.452*b2.mV))+1)*q_h
    return alpha_h/(alpha_h + beta_h) * (1 - 0.18*mut_val) + 0.18*mut_val


def m_inf_wt(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_m = 2.2**(temp_diff/(10*b2.kelvin))
    beta_m = 0.1133/b2.ms*(v_shifted+30.253*b2.mV) / \
        (np.exp((v_shifted+30.253*b2.mV)/(2.848*b2.mV))-1)*q_m
    alpha_m = 0.2567/b2.ms*(-(v_shifted+60.84*b2.mV)) / \
        (np.exp(-(v_shifted+60.84*b2.mV)/(9.722*b2.mV))-1)*q_m
    return alpha_m/(alpha_m+beta_m)


def m_inf_mut(v):
    v_shifted = v-20*b2.mV
    temp_diff = 1.5 * b2.kelvin
    q_m = 2.2**(temp_diff/(10*b2.kelvin))
    beta_m = 0.1133/b2.ms*(v_shifted+30.253*b2.mV) / \
        (np.exp((v_shifted+30.253*b2.mV)/(2.848*b2.mV))-1)*q_m
    alpha_m = 0.2567/b2.ms*(-(v_shifted+80.84*b2.mV)) / \
        (np.exp(-(v_shifted+80.84*b2.mV)/(9.722*b2.mV))-1)*q_m
    return alpha_m/(alpha_m+beta_m)


# def create_autofiles(json_path, bif_par: str, auto_dir, params_bif, mut_val: float = None):
#     # mutval bigger than 0

#     neuron_snap = generic_neuron_from_json(
#         json_path, strIapp=bif_par, mut_par=mut_val)

#     # neuron_snap.p["mut_fac"] = mut_val

#     print(neuron_snap)
#     # bifurcation parameters for auto (without physical units)
#     params_auto_bif = {bif_par: float(re.findall(
#         r"[-+]?\d*\.\d+|[-+]?\d+", params_bif[bif_par])[0])}
#     print(params_auto_bif)
#     # extract information useful to create auto files (variable names, right hand side of differential equation, ...)
#     var, rhs, spike_criterion, jac, inits_for_auto = get_expressions_and_ss(
#         neuron_snap, params_bif, params_auto_bif, bif_par, mut_val)
#     with temp_chdir(auto_dir):
#         unames, parnames = autoutils.writeFP(
#             f"wang_{bif_par}", bifpar=params_auto_bif, rhs=rhs, var=var, bc=[], ic=[])
#     return unames, parnames, inits_for_auto, params_auto_bif


# def run_auto(bif_par, output_dir_auto, model="wang", model_path="../cfg/wang_buzsaki_hu.json", bif_par_val: str = "0.0 * uA / (cm ** 2)") -> tuple[str, str, str]:
#     unames, parnames, inits_for_auto, params_auto_bif = create_autofiles(
#         model_path, bif_par, output_dir_auto, {bif_par: bif_par_val})

#     fname_eq_fwd = f'{model}_branch_eq_fwd'
#     fname_eq_bwd = f'{model}_branch_eq_bwd'
#     fname_lc = f'{model}_branch_lc'

#     with temp_chdir(output_dir_auto):
#         print("forward\n")
#         branch_eq_fwd = auto.run(inits_for_auto, PAR=params_auto_bif,
#                                  e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
#                                  ICP=[bif_par],
#                                  ILP=1,
#                                  NMX=10000,
#                                  NPR=1000)
#         auto.sv(branch_eq_fwd, fname_eq_fwd)
#         print("\n")
#         print("backward\n")
#         branch_eq_bwd = auto.run(inits_for_auto, PAR=params_auto_bif,
#                                  e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
#                                  DS="-",
#                                  ICP=[bif_par],
#                                  ILP=1,
#                                  NMX=10000,
#                                  NPR=100,
#                                  UZSTOP={1: 0})
#         auto.sv(branch_eq_bwd, fname_eq_bwd)
#         print("\nLimit cycles\n")
#         # branch of limit cycles: start from the Hopf bifurcation
#         # important AUTO parameters here are: IRS, ICP, IPS and IPLT."K_i": "158.0 * mM - Na_i",
#         branch_lc = auto.run(s=f'{model}_branch_eq_fwd', IRS='HB2',
#                              e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
#                              ICP=[bif_par, 'period'], IPS=2, IPLT=-1,
#                              NTST=300, DS=0.1,
#                              ILP=1,
#                              NMX=10000,
#                              NPR=1000, STOP="LP23")

#         auto.sv(branch_lc, fname_lc)
#         return fname_eq_fwd, fname_eq_bwd, fname_lc


# def run_auto_both(bif_par, output_dir_auto, model="wang", model_path="../cfg/wang_buzsaki_hu.json", bif_par_val: str = "0.0 * uA / (cm ** 2)") -> tuple[str, str, str, str]:
#     unames, parnames, inits_for_auto, params_auto_bif = create_autofiles(
#         model_path, bif_par, output_dir_auto, {bif_par: bif_par_val})

#     fname_eq_fwd = f'{model}_branch_eq_fwd'
#     fname_eq_bwd = f'{model}_branch_eq_bwd'
#     fname_lc_1 = f'{model}_branch_lc_1'
#     fname_lc_2 = f'{model}_branch_lc_2'

#     with temp_chdir(output_dir_auto):
#         print("forward\n")
#         branch_eq_fwd = auto.run(inits_for_auto, PAR=params_auto_bif,
#                                  e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
#                                  ICP=[bif_par],
#                                  ILP=1,
#                                  NMX=10000,
#                                  NPR=1000)
#         auto.sv(branch_eq_fwd, fname_eq_fwd)
#         print("\n")
#         print("backward\n")
#         branch_eq_bwd = auto.run(inits_for_auto, PAR=params_auto_bif,
#                                  e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
#                                  DS="-",
#                                  ICP=[bif_par],
#                                  ILP=1,
#                                  NMX=10000,
#                                  NPR=100,
#                                  UZSTOP={1: 0})
#         auto.sv(branch_eq_bwd, fname_eq_bwd)
#         print("\nLimit cycle HB2\n")
#         # branch of limit cycles: start from the Hopf bifurcation
#         # important AUTO parameters here are: IRS, ICP, IPS and IPLT."K_i": "158.0 * mM - Na_i",
#         branch_lc_1 = auto.run(s=f'{model}_branch_eq_fwd', IRS='HB2',
#                                e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
#                                ICP=[bif_par, 'period'], IPS=2, IPLT=-1,
#                                NTST=300, DS=0.1,
#                                ILP=1,
#                                NMX=10000,
#                                NPR=1000, STOP="LP23")

#         auto.sv(branch_lc_1, fname_lc_1)

#         print("\nLimit cycles HB1\n")
#         branch_lc_2 = auto.run(s=f'{model}_branch_eq_fwd', IRS='HB1',
#                                e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
#                                ICP=[bif_par, 'period'], IPS=2, IPLT=-1,
#                                NTST=300, DS=0.1,
#                                ILP=1,
#                                NMX=10000,
#                                NPR=1000, STOP="LP23", UZSTOP={1: 0})
#         auto.sv(branch_lc_2, fname_lc_2)

#         return fname_eq_fwd, fname_eq_bwd, fname_lc_1, fname_lc_2
