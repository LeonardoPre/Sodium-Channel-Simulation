import sys
import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import brian2 as b2

# It's good practice to add the path to your utility modules at the top
# and then import them.
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
import utils.model_utils as model_utils

# Define constants for file paths and configurations
DHIFALLAH_WT_DATA_PATH = "../../dhifallah/wt_fig_3.csv"
DHIFALLAH_MUT_DATA_PATH = "../../dhifallah/mut_fig_3.csv"
OUTPUT_FIG_DIR = "../../figs/"
OUTPUT_FIG_NAME = "h_inf.png"

# Color palette
PALETTE = sns.color_palette("viridis", 5)

def load_data(wt_path, mut_path):
    """Loads the Dhifallah data from CSV files."""
    try:
        dhifallah_wt = pd.read_csv(wt_path)
        dhifallah_mut = pd.read_csv(mut_path)
        # Clean column names if necessary (e.g., remove leading/trailing spaces)
        dhifallah_wt.columns = [col.strip() for col in dhifallah_wt.columns]
        dhifallah_mut.columns = [col.strip() for col in dhifallah_mut.columns]
        return dhifallah_wt, dhifallah_mut
    except FileNotFoundError:
        print(f"Error: One or both data files not found:\n{wt_path}\n{mut_path}")
        sys.exit(1)
    except Exception as e:
        print(f"Error loading data: {e}")
        sys.exit(1)

def plot_h_infinity(ax, legend_ax, v_values, dhifallah_wt, dhifallah_mut):
    """Plots the h_infinity curves and scatter data."""
    color_ind = 0
    labels = []
    handles = []
    for i in np.arange(0, 1.25, 0.25):
        color = PALETTE[color_ind]
        p = ax.plot(v_values / b2.mV,
                list(map(lambda x: model_utils.h_inf_mut(x, i), v_values)),
                color=color, alpha=0.9, label=rf"$h_{{\infty}}$ ({i:.2f})")
        labels.append(p[0].get_label())
        handles.append(p[0])
        color_ind += 1

    p = ax.plot(v_values / b2.mV,
            list(map(model_utils.m_inf_wt, v_values)),
            color='black', alpha=0.9, label=r'$m_{\infty}$ (all)')

    s1 = ax.scatter(dhifallah_wt["x"], dhifallah_wt["y"], color=PALETTE[0],
               alpha=0.9, label=r'$h_{\infty}$')
    s2 = ax.scatter(dhifallah_mut["x"], dhifallah_mut["y"], color=PALETTE[-1],
               alpha=0.9, label=r'$h_{\infty}$')

    ax.set_ylabel(r"$h_{\infty}$")

    #legend
    handles.extend([p[0], s1, s2])
    labels.extend([h.get_label() for h in handles])
    legend_ax.legend(
        handles=handles, 
        labels=labels, 
        title=r"${\rm data}^4$", 
        loc='upper right', 
        frameon=True,  # Enables the box around the legend
        fancybox=True,  # Optional: Disable rounded corners
        edgecolor='black',  # Set the edge color of the box
        facecolor='white',   # Set the background color of the box
        handlelength=0.75,  # Adjust the length of the legend handles
        bbox_to_anchor=(1.5, 1),  # Adjusted to place the legend within the plot area
        fontsize=14,  # Adjust font size for better readability
    )
    #plt.gca().add_artist(legend)  # Add the legend to the plot
    ax.set_xlim([-90, 40])
    ax.set_ylim([0, 1.1])

def plot_tau_h(ax, v_values):
    """Plots the tau_h curve."""
    ax.plot(v_values / b2.mV,
            list(map(model_utils.tau_h_mut, v_values)), # Assuming tau_h_mut can be used generally or provide wt if different
            color='black', alpha=0.9, label=r'$\tau_h$')
    ax.set_ylabel(r"$\tau_{h}$ (ms)")
    ax.set_xlabel(r"V (mV)")
    #ax.legend(loc='center right', ncol=1) # Adjusted ncol for single legend item

def plot_sigmoid(ax, legend_ax):
    """Main function to generate and save the plot."""
    dhifallah_wt, dhifallah_mut = load_data(DHIFALLAH_WT_DATA_PATH, DHIFALLAH_MUT_DATA_PATH)

    v_values = np.linspace(-100, 50, 500) * b2.mV # Adjusted range for typical activation curves

    # plt.rcParams["text.usetex"] = True # Uncomment if LaTeX is needed and installed


    # Remove right and top spines for all axes
    
    ax.spines[['right', 'top']].set_visible(False)

    plot_h_infinity(ax, legend_ax, v_values, dhifallah_wt, dhifallah_mut)
    #plot_tau_h(ax[1], v_values)

    plt.tight_layout(rect=[0, 0, 0.85, 1]) # Adjust layout to make space for the legend of the top plot

    # Ensure output directory exists
    

if __name__ == "__main__":
    pass
    # fig, axes = plt.subplots(2, 1, sharex=True, figsize=(6, 7)) # Adjusted figsize for better legend placement
    # plot_sigmoid(axes[0])
    # os.makedirs(OUTPUT_FIG_DIR, exist_ok=True)
    # output_path = os.path.join(OUTPUT_FIG_DIR, OUTPUT_FIG_NAME)
    # try:
    #     fig.savefig(output_path, bbox_inches='tight')
    #     print(f"Figure saved to {output_path}")
    # except Exception as e:
    #     print(f"Error saving figure: {e}")