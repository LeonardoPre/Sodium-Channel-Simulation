import matplotlib.pyplot as plt
import seaborn as sns # Used for palette, though not directly in refactored plot functions
import numpy as np
import os
from matplotlib.cm import get_cmap

import brian2 as b2
from load_model import Model

# It's good practice to ensure Brian2 is imported if its units are used in helper functions.
# If solution data comes with Brian2 units, b2 will be needed for conversions.
# For this refactoring, 'b2' is imported in the `if __name__ == "__main__":` block
# and assumed to be available in the scope of `plot_individual_traces`.

# --- Constants ---
# Consider making FIG_DIR relative to the script's location for robustness:
# SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
# FIG_DIR = os.path.join(SCRIPT_DIR, "../../poster/images/")
FIG_DIR = "../../poster/images/"
FIG_NAME = "trace.eps"
TIME_SPAN = 0.0015 # Default time span for x-axis zoom
MAJ_TICK_WIDTH = 2 # Major tick width for plot styling

# --- Helper Functions ---
def annotate_blended(ax, text, xy, xtrans=None, ytrans=None, **kwargs):
    """Annotates text on an axis using blended transformations."""
    from matplotlib.transforms import blended_transform_factory

    if xtrans is None:
        xtrans = ax.transData
    if ytrans is None:
        ytrans = ax.transAxes
    trans = blended_transform_factory(x_transform=xtrans, y_transform=ytrans)
    return ax.annotate(text, xy, xycoords=trans, **kwargs)

def plot_individual_traces(ax_voltage, ax_current, solution, **kwargs):
    """
    Plots voltage and current traces on the given axes.
    'solution' is expected to be a dictionary from a Brian2 simulation.
    'b2_module' is the imported brian2 library instance.
    """
    time_s = solution["t"] / b2.second
    voltage_mv = solution["v"] / b2.mV

    ax_voltage.plot(time_s, voltage_mv, color="k", **kwargs)

    # Define colors for current traces using viridis colormap
    viridis = get_cmap("viridis")
    color_na = viridis(0.2)  # A color from the viridis colormap
    color_k = viridis(0.8)  # Another color from the viridis colormap

    # Ensure current values are 1D numpy arrays
    i_na_values = np.array(solution["I_Na"]).flatten()
    i_k_values = np.array(solution["I_K"]).flatten() # Assuming I_K is stored as positive outward current

    ax_current.plot(time_s, i_na_values, color=color_na, label=r"$I_{\rm Na}$", **kwargs)
    ax_current.plot(time_s, -i_k_values, color=color_k, label=r"$-I_{\rm K}$", **kwargs)
    
    # Fill area under the upper envelope of the plotted I_Na and -I_K traces (from y=0)
    ax_current.fill_between(time_s, 0, np.maximum(i_na_values, -i_k_values),
                            color="grey", alpha=0.5, interpolate=True)

def configure_trace_panel(ax_voltage, ax_current, title_parts, time_start, current_ylim,
                          is_wt_panel=True, show_yticklabels_voltage=True, show_yticklabels_current=True):
    """Configures a panel (pair of voltage and current axes) with titles, limits, labels, etc."""
    
    ax_voltage.set_title("\n".join(title_parts))
    ax_voltage.set_xlim([time_start, time_start + TIME_SPAN])
    ax_current.set_xlim([time_start, time_start + TIME_SPAN])
    ax_current.set_ylim(current_ylim)

    if show_yticklabels_voltage:
        ax_voltage.set_ylabel("voltage (mV)")
    else:
        plt.setp(ax_voltage.get_yticklabels(), visible=False)

    if show_yticklabels_current:
        ax_current.set_ylabel(u"current (\u00B5A/cm\u00B2)")
    else:
        plt.setp(ax_current.get_yticklabels(), visible=False)

    if is_wt_panel:
        # Add scale bar for WT current plot
        ax_current.plot([time_start + 0.0008, time_start + 0.0018], [1.2, 1.2], color="k")
        annotate_blended(ax_current, "1 ms", [0.4, 0.95], xtrans=ax_current.transAxes, ytrans=ax_current.transAxes)
    else:
        # Add legend for MUT current plot
        ax_current.legend(frameon=0, loc='best')

    # Disable x-ticks for these trace plots as per original styling
    ax_voltage.tick_params(axis='x', which='both', bottom=False, labelbottom=False)
    ax_current.tick_params(axis='x', which='both', bottom=False, labelbottom=False)

def setup_plot_style():
    """Sets global matplotlib parameters for the plot."""
    plt.rcParams.update({
        'text.usetex': False, # Set to True if LaTeX is available and desired
        "font.size": 17,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        'legend.fontsize': 14,
        'legend.title_fontsize': 14,
        'lines.linewidth': 2.5,
        'axes.linewidth': 1.5,
        'xtick.major.width': MAJ_TICK_WIDTH,
        'xtick.minor.width': 1.0,
        'ytick.major.width': MAJ_TICK_WIDTH,
        'ytick.minor.width': 1.0,
    })

# --- Main Plotting Logic ---
def generate_overlap_plot(axes, solution_wt_data, solution_mut_data):
    """
    Generates and saves the main overlap plot.
    'b2_module' is the imported brian2 library instance, needed for unit conversions.
    """
    setup_plot_style()
    

    # Assign axes for clarity
    ax_voltage_wt, ax_voltage_mut = axes[0]
    ax_current_wt, ax_current_mut = axes[1]

    # Plot Wild type panel
    plot_individual_traces(ax_voltage_wt, ax_current_wt, solution_wt_data)
    configure_trace_panel(
        ax_voltage_wt, ax_current_wt,
        title_parts=[r"Wild type", r"($\lambda=0$)"],
        time_start=0.1657, # Specific time window for WT
        current_ylim=[-4, 20],
        is_wt_panel=True,
        show_yticklabels_voltage=True,
        show_yticklabels_current=True
    )

    # Plot Mutation panel
    plot_individual_traces(ax_voltage_mut, ax_current_mut, solution_mut_data)
    configure_trace_panel(
        ax_voltage_mut, ax_current_mut,
        title_parts=[r"FHM-3 mutation", r"($\lambda=1$)"],
        time_start=0.16, # Specific time window for MUT
        current_ylim=[-25, 4],
        is_wt_panel=False,
        show_yticklabels_voltage=False,
        show_yticklabels_current=False
    )

    # Share y-axes between WT and MUT plots
    ax_voltage_wt.sharey(ax_voltage_mut)
    ax_current_wt.sharey(ax_current_mut)

    # Beautify figure: remove specified spines
    for ax_row in axes:
        for ax in ax_row:
            # Original code removed 'bottom' spine for all.
            # If x-labels were to be added to current plots, 'bottom' should be kept for them.
            ax.spines[['right', 'top', "bottom"]].set_visible(False)


# --- Script Execution ---
if __name__ == "__main__":
    model = Model.load_model("wang_buzsaki_hu_mut_new")
    generate_overlap_plot(model.solution_wt, model.solution_mut, b2)