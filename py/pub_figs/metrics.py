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
from enum import StrEnum

from load_model import Model

from scipy.signal import find_peaks
# from utils import auto_helper

plt.rcParams.update({
    'legend.frameon': False})


class MetricType(StrEnum):
    NA_ENTRY_RATIO = "na_entry_ratio"
    CHARGE_SEPARATION = "charge_seperation"
    NA_CHARGE_TO_MIN = "na_charge_to_min"
    IO_INTEGRAL = "io_integral"
    
    def make_title(self):
        """Generates a title for the metric."""
        titles = {
            self.NA_ENTRY_RATIO: "Na Entry Ratio",
            self.CHARGE_SEPARATION: "Charge Separation",
            self.NA_CHARGE_TO_MIN: "Na Charge to Min",
            self.IO_INTEGRAL: "I/O Integral"
        }
        return titles.get(self, "Unknown Metric")

class Metrics:

    def __init__(self, solution, around_peak, mutation: bool = False, labelsize=14, ticksize=10, titlesize=16, legendsize=10, path: str | None = None,
                 figsize=(9, 9)):
        self.solution = solution
        self.around_peak = around_peak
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
        self.unit = (b2.uA/b2.cm2)
        self.I_Na = np.array((self.solution["I_Na"]/self.unit).flatten())
        self.I_K = np.array((self.solution["I_K"]/self.unit).flatten())
        self.x = np.array(self.solution["t"]/b2.second)
        self.v = np.array(self.solution["v"].flatten()/b2.mV)
        
    
    @property
    def last_peak_na(self):
        peaks_na, _ = find_peaks(-self.I_Na)# minus to find local minima
        last_peak_na = peaks_na[-1] if len(peaks_na) > 0 else None
        if last_peak_na is None:
            print("No peaks found in the data.")
            raise ValueError("No peaks found in the data.")
        return last_peak_na
    
    @property
    def last_peak_k(self):
        peaks_k, _ = find_peaks(self.I_K)
        last_peak_k = peaks_k[-1] if len(peaks_k) > 0 else None
        if last_peak_k is None:
            print("No peaks found in the data.")
            raise ValueError("No peaks found in the data.")
        return last_peak_k


    def _save_fig(self, fig, filename):
        if self.mutation:
            fig.savefig(os.path.join(
                self.path, f"{filename}_mut.png"), bbox_inches='tight')
        else:
            fig.savefig(os.path.join(
                self.path, f"{filename}_no_mut.png"), bbox_inches='tight')

    def io_integral(self, plot: bool = True, fig=None, ax=None, xticks=None, yticks=None, set_labels=True):
        
        I_Na = self.I_Na
        I_K = self.I_K
        x = self.x

        last_peak_na = self.last_peak_na
        last_peak_k = self.last_peak_k
        

        x_limits = (x[last_peak_na] - self.around_peak, x[last_peak_na] + self.around_peak)
        #print(f"x limits: {x_limits}")
        print(x[last_peak_na])
        # Get the indices corresponding to the x limits
        start_index = np.where(x >= x_limits[0])[0][0]
        end_index = np.where(x <= x_limits[1])[0][-1]

        if plot:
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
            
            
            ax.axvline(x[self.last_peak_na], color="red", linestyle="--", alpha=0.7)
            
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

    def na_entry_ratio(self, plot: bool = False, axes: None | tuple[plt.Axes, plt.Axes] = None, fig=None, xticks=None, yticks=None, y_limits=None, set_labels=True):
        x = self.x
        y = self.I_Na
        v = self.v

        last_peak_na = self.last_peak_na
        # Get the indices corresponding to the x limits
        x_limits = (x[last_peak_na] - self.around_peak, x[last_peak_na] + self.around_peak)

        start_index = np.where(x >= x_limits[0])[0][0]
        end_index = np.where(x <= x_limits[1])[0][-1]
        # Get the subset of x and y values within the x limits
        x_subset = x[start_index:end_index+1]
        y_subset = y[start_index:end_index+1]
        v_subset = v[start_index:end_index+1]

        if plot:
            if axes is None or fig is None:
                fig, axes = plt.subplots(2, 1, sharex=True, figsize=(9, 9))

            # set the tick attributes
            for ax in axes:
                ax.tick_params(axis='both', which='major', labelsize=self.ticksize)

            ax = axes[0]
            ax.plot(x_subset, v_subset, color="black")

        peaks, _ = find_peaks(v_subset)
        max_peak = np.argmax(v_subset)

        if plot:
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
        #print(integral, integral_until_peak)
        return round(integral/integral_until_peak, 2)

    def charge_seperation(self, plot: bool = False, ax=None, fig=None, xticks=None, y_limits=None, yticks=None):
        # plt.rcParams['text.usetex'] = True
        t = self.x
        i_na = self.I_Na
        i_k = self.I_K
        i_k = i_k * -1

        last_peak_na = self.last_peak_na
        # Get the indices corresponding to the x limits
        x_limits = (t[last_peak_na] - self.around_peak, t[last_peak_na] + self.around_peak)

        start_index = np.where(t >= x_limits[0])[0][0]
        end_index = np.where(t <= x_limits[1])[0][-1]
        # Get the subset of x and y values within the x limits
        t_subset = t[start_index:end_index+1]
        i_na_subset = i_na[start_index:end_index+1]
        i_k_subset = i_k[start_index:end_index+1]

        shared = np.maximum(i_na_subset, i_k_subset)
        area_na = np.trapz(i_na_subset, t_subset)


        if plot:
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
        return area_non_overlap/area_na

    @staticmethod
    def _dist(a, b):
        return np.linalg.norm(a-b)

    def na_charge_to_min(self, plot: bool = False, fig=None, ax=None, coords: tuple[float, float] = (0.0, 0.0), xticks=None, ylimits=None, yticks=None):

        t = self.x # Convert to ms
        i_na = self.I_Na
        v = self.v

        last_peak_na = self.last_peak_na
        # Get the indices corresponding to the x limits
        x_limits = (t[last_peak_na] - self.around_peak, t[last_peak_na] + self.around_peak)

        start_index = np.where(t >= x_limits[0])[0][0]
        end_index = np.where(t <= x_limits[1])[0][-1]
        # start_index = np.where(t >= x_limits[0])[0][0]
        # end_index = np.where(t <= x_limits[1])[0][-1]

        t_subset = t[start_index:end_index+1]
        i_na_subset = i_na[start_index:end_index+1]
        v_subset = v[start_index:end_index+1]
        integral = np.trapz(i_na_subset, t_subset)
        max_v = np.max(v_subset)
        min_v = np.min(v_subset)
        C_m = 0.9

        if plot:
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
            # x, y = coords
            # ax.text(x, y, round(
            #     abs(integral/(self._dist(max_v, min_v) * C_m)), 3), fontsize=self.labelsize)

            if xticks:
                ax.set_xticks(xticks)

            if yticks is not None:
                ax.set_yticks(yticks)

            if ylimits:
                ax.set_ylim(ylimits)

            if self.path:
                self._save_fig(fig, "na_charge_to_min")

        return abs(integral/(self._dist(max_v, min_v) * C_m))* 1000  # Convert to mC

def metric_multiple_I_app(metric_func: str, ax: plt.Axes, I_apps: list[float], plot: bool = True):
    ratios = []

    I_apps = [f"{value} * uA / (cm ** 2)" for value in I_apps]
    for I_app in I_apps:
        model = Model.load_model("wang_buzsaki_hu_mut_new")
        model.params["I_app"] = I_app
        solution_wt = model.solution_wt
        solution_mut = model.solution_mut

        metrics_wt = Metrics(solution_wt, 0.001, mutation=False)
        metrics_mut = Metrics(solution_mut, 0.001, mutation=True)

        # Get the method by name, bound to instance
        wt_value = getattr(metrics_wt, metric_func)(plot=False)
        mut_value = getattr(metrics_mut, metric_func)(plot=False)
        
        print(f"{metric_func} for I_app {I_app}: WT = {wt_value}, Mut = {mut_value}")
        ratios.append((I_app, wt_value, mut_value))

    if plot:
        I_apps, wt_vals, mut_vals = zip(*ratios)
        #fig, ax = plt.subplots()
        color_scheme = sns.color_palette("viridis", 2)
        ax.scatter(I_apps, wt_vals, label="WT", marker='o', color=color_scheme[0])
        ax.scatter(I_apps, mut_vals, label="Mut", marker='o', color=color_scheme[1])
        ax.set_xlabel(r"$I_{\rm app}$"+u" (\u00B5A/cm\u00B2)")
        ax.set_xticklabels([tick.get_text().split()[0] for tick in ax.get_xticklabels()])
        ax.set_ylabel(metric_func.make_title(), fontsize=18)
        ax.legend(frameon=True, edgecolor='black')  # Add a visible box around the legend
        ax.spines[['right', 'top']].set_visible(False)
        #plt.show()

def na_entry_multiple(ax: plt.Axes, I_apps: list[float], plot: bool = True):
    metric_multiple_I_app(MetricType.NA_ENTRY_RATIO, ax, I_apps, plot=plot)

def charge_separation_multiple(ax: plt.Axes, I_apps: list[float],  plot: bool = True):
    metric_multiple_I_app(MetricType.CHARGE_SEPARATION, ax, I_apps, plot=plot)

def na_charge_to_min_multiple(ax: plt.Axes, I_apps: list[float], plot: bool = True):
    metric_multiple_I_app(MetricType.NA_CHARGE_TO_MIN, ax, I_apps, plot=plot)







if __name__ == "__main__":
    pass