
import os
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.gridspec as gridspec
import sys
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from utils import auto_helper
from utils import plot_helper


MODEL_NAME = "wang_buzsaki_hu_mut_new"
AUTODIR = "../output/auto/cressmann/hopf"

def plot_bifurcation_wang(axes, model_name=MODEL_NAME, autodir=AUTODIR, save_path=None):
    def my_plot(axes, run, var_idx=0, ax_freq_additional=None, do_inset=False, show_instable=False, linestyle_instable=None, lw=1.5):
        ax = axes[0]
        runs_to_plot = [
            f'{model_name}_{run}_branch_eq_fwd',
            f'{model_name}_{run}_branch_eq_bwd',
            f'{model_name}_{run}_branch_lc',
            f'{model_name}_{run}_branch_lc_2',
        ]
        auto_helper.plot_bd(ax, runs_to_plot, var_idx=var_idx, directory=autodir, index=1, linewidth=lw)
        lw_dot = lw * 1.2
        if do_inset:
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[2], 0, 'UZ1', 'big HOM', label_legend="big HOM", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[2], -1, 'UZ1', 'big HOM', label_legend="big HOM", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[3], -1, 'MX1', 'HOM', label_legend="small HOM", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[0], 0, 'HB1', 'HB', label_legend="Hopf", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[0], 0, 'LP1', 'SN', label_legend="Fold", linewidth=lw_dot)
            
            ins_loc = [0.26, 0.17, 0.32, 0.3]
            ax_ins = ax.inset_axes(ins_loc)
            auto_helper.plot_bd(ax_ins, runs_to_plot, var_idx=var_idx, directory=autodir, index=1, linewidth=lw)
            auto_helper.plot_one_special_point(ax_ins, autodir, runs_to_plot[0], 0, 'HB1', 'HB', label_legend="Hopf", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax_ins, autodir, runs_to_plot[0], 0, 'LP1', 'SN', label_legend="Fold", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax_ins, autodir, runs_to_plot[3], 0, 'MX1', 'HOM', label_legend="small HOM", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax_ins, autodir, runs_to_plot[3], -1, 'MX1', 'HOM', label_legend="small HOM", linewidth=lw_dot)
            ax_ins.set_xlim([0.788, 0.802])
            ax_ins.set_ylim([-66, -63])
            ax.indicate_inset_zoom(ax_ins, edgecolor="grey", zorder=0.01)
            ax_ins.set_xticks([])
            ax_ins.set_yticks([])
        else:
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[2], 0, 'LP1', 'LPC', label_legend="LC fold", linewidth=lw_dot)
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[2], -1, 'LP1', 'LPC', label_legend="LC fold", linewidth=lw_dot)
            auto_helper.plot_bd_fix_issue_wrong_stability(ax, runs_to_plot[2], var_idx=var_idx, directory=autodir, index=1, LC_fold_label="LP1", linewidth=lw)
            auto_helper.plot_one_special_point(ax, autodir, runs_to_plot[0], 0, 'HB1', 'HB', label_legend="Hopf", linewidth=lw_dot)

        ax.set_ylim([-99, 60])

        ax_freq = axes[1]
        auto_helper.plot_freq(ax_freq, autodir, [f'{model_name}_{run}_branch_lc'], show_instable=show_instable,
                              color="k", linestyle_instable=linestyle_instable, linewidth=lw)
        ax_freq.set_ylim([0, 150])

        if ax_freq_additional:
            auto_helper.plot_freq(ax_freq_additional, autodir, [f'{model_name}_{run}_branch_lc'], show_instable=False,
                                  color="gray", label="wild type", linewidth=lw)
            plot_helper.my_legend(ax_freq_additional, loc="center right")


    ax_bd_wt = axes[0][0]
    ax_bd_mut = axes[0][1]
    ax_freq_wt = axes[1][0]
    ax_freq_mut = axes[1][1]

    palette = sns.color_palette("viridis", 5)

    # Plot wild type
    my_plot([ax_bd_wt, ax_freq_wt], run=0, var_idx=0, do_inset=False, ax_freq_additional=ax_freq_mut)
    plot_helper.my_legend(ax_bd_wt, loc="center right", frameon=False, ncol=1)
    ax_bd_wt.set_ylabel("voltage (mV)")
    ax_freq_wt.set_xlabel(r"$I_{\rm app}$"+u" (\u00B5A/cm\u00B2)")
    ax_freq_wt.set_ylabel("frequency (Hz)")
    ax_bd_wt.set_xlim([0, 5])
    ax_freq_wt.set_xlim([0, 5])
    ax_bd_wt.set_title(r"Wild type ($\lambda=0$)")
    ax_bd_wt.set_yticks([-80, -40, 0, 40])

    # Plot mutant
    my_plot([ax_bd_mut, ax_freq_mut], run=1, var_idx=0, do_inset=True, show_instable=True, linestyle_instable="-")
    plot_helper.my_legend(ax_bd_mut, loc=[0.6, 0.23], frameon=False, ncol=1)
    ax_bd_mut.set_title(r"FHM-3 mutation ($\lambda=1$)")
    ax_freq_mut.set_xlabel(r"$I_{\rm app}$"+u" (\u00B5A/cm\u00B2)")
    ax_bd_mut.set_xlim([0, 5])
    ax_freq_mut.set_xlim([0, 5])
    ax_bd_mut.set_yticks([-80, -40, 0, 40])

    # Clean up tick labels
    plt.setp(ax_bd_wt.get_xticklabels(), visible=False)
    plt.setp(ax_bd_mut.get_xticklabels(), visible=False)
    plt.setp(ax_freq_mut.get_yticklabels(), visible=False)
    plt.setp(ax_bd_mut.get_yticklabels(), visible=False)