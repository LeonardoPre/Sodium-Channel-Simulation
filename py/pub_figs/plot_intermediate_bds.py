from utils import auto_helper
from utils import plot_helper
import matplotlib.pyplot as plt
import os
import sys

# get the parent directory
parent_dir = os.path.abspath(os.path.join(os.getcwd(), '..'))
# add it to the system path
if parent_dir not in sys.path:
    sys.path.insert(0, parent_dir)
# now we can import modules from the parent directory


AUTODIR = "../output/auto/cressmann/hopf"
MODEL_NAME = "wang_buzsaki_hu_mut"


def my_plot_only_bd(ax, run, runs_to_plot, var_idx=0, do_inset=False, LC_fold=False, SNIC=False, bigHOM=False, LC_fold_run_name=None, HOM=False, LC_fold_label=None, lw=1.5):
    lw_dot = lw*1.2
    auto_helper.plot_bd(ax, runs_to_plot, var_idx=var_idx,
                        directory=AUTODIR, index=1, linewidth=lw)
    auto_helper.plot_one_special_point(
        # mark the Hopf bifurcation
        ax, AUTODIR, runs_to_plot[0], 0, "HB1", "HB", label_legend="Hopf", linewidth=lw_dot)
    auto_helper.plot_one_special_point(
        ax, AUTODIR, runs_to_plot[0], 0, 'LP1', 'SN', label_legend="Fold", linewidth=lw_dot)
    auto_helper.plot_one_special_point(
        ax, AUTODIR, runs_to_plot[0], 0, 'LP2', 'SN', label_legend="Fold", linewidth=lw_dot)
    if LC_fold:
        auto_helper.plot_one_special_point(
            ax, AUTODIR, LC_fold_run_name, 0, LC_fold_label, 'LPC', label_legend="LC fold", linewidth=lw_dot)
        auto_helper.plot_one_special_point(
            ax, AUTODIR, LC_fold_run_name, -1, LC_fold_label, 'LPC', label_legend="LC fold", linewidth=lw_dot)
    # plot stable LC as stables (seems that there is issue with Floquet multipliers in auto)
    auto_helper.plot_bd_fix_issue_wrong_stability(
        ax, LC_fold_run_name, var_idx=var_idx, directory=AUTODIR, index=1, LC_fold_label=LC_fold_label, linewidth=lw)
    if SNIC:
        auto_helper.plot_one_special_point(
            ax, AUTODIR, runs_to_plot[2], 0, 'MX1', 'SNIC', label_legend=None, linewidth=lw_dot)
        auto_helper.plot_one_special_point(
            ax, AUTODIR, runs_to_plot[2], -1, 'MX1', 'SNIC', label_legend="SNIC", linewidth=lw_dot)
    if bigHOM:
        auto_helper.plot_one_special_point(
            ax, AUTODIR, runs_to_plot[2], 0, 'UZ1', 'big HOM', label_legend=None, linewidth=lw_dot)
        auto_helper.plot_one_special_point(
            ax, AUTODIR, runs_to_plot[2], -1, 'UZ1', 'big HOM', label_legend="big HOM", linewidth=lw_dot)
    if HOM:
        auto_helper.plot_one_special_point(
            ax, AUTODIR, runs_to_plot[3], 0, 'UZ1', 'HOM', label_legend="small HOM", linewidth=lw_dot)
        auto_helper.plot_one_special_point(
            ax, AUTODIR, runs_to_plot[3], -1, 'UZ1', 'HOM', label_legend="small HOM", linewidth=lw_dot)
    ax.set_xlim([0.9, 2.2])
    ax.set_ylim([-95, 50])
    if do_inset:
        ins_loc = [0.07, 0.46, 0.28, 0.4]
        ax_ins = ax.inset_axes(ins_loc)
        auto_helper.plot_bd(ax_ins, runs_to_plot, var_idx=var_idx,
                            directory=AUTODIR, index=1, linewidth=lw)
        auto_helper.plot_special_points(
            ax_ins, AUTODIR, runs_to_plot, var_idx=var_idx, types=["HB"], linewidth=lw_dot)
        ax_ins.set_xlim([0.6952, 0.6954])
        ax_ins.set_ylim([-64.7, -64.4])
        ax.indicate_inset_zoom(ax_ins, edgecolor="grey", zorder=0.01)
        ax_ins.set_xticks([])
        ax_ins.set_yticks([])
        ax.legend()

    # ax.set_xlabel(u"input current (\u00B5A/cm\u00B2)")


def do_plot_1(ax, mut_factor):
    runs_to_plot = [f'{MODEL_NAME}_{mut_factor}_branch_eq_fwd',
                    f'{MODEL_NAME}_{mut_factor}_branch_eq_bwd', f'{MODEL_NAME}_{mut_factor}_branch_lc_from_hb1']
    my_plot_only_bd(ax, mut_factor, runs_to_plot, LC_fold=True,
                    LC_fold_run_name=f'{MODEL_NAME}_{mut_factor}_branch_lc_from_hb1', LC_fold_label="LP1")
    plot_helper.my_legend(ax, loc=[0.4, 0.5])


def do_plot_2(ax, mut_factor):
    runs_to_plot = [f'{MODEL_NAME}_{mut_factor}_branch_eq_fwd', f'{MODEL_NAME}_{mut_factor}_branch_eq_bwd',
                    # , f'{MODEL_NAME}_{mut_factor}_branch_lc_from_hb1']
                    f'{MODEL_NAME}_{mut_factor}_branch_lc', f'{MODEL_NAME}_{mut_factor}_branch_lc_2']
    my_plot_only_bd(ax, mut_factor, runs_to_plot, LC_fold=True,
                    LC_fold_run_name=f'{MODEL_NAME}_{mut_factor}_branch_lc', LC_fold_label="LP1", SNIC=True, HOM=True)
    plot_helper.my_legend(ax, loc=[0.28, 0.38])


def do_plot_3(ax, mut_factor):
    runs_to_plot = [f'{MODEL_NAME}_{mut_factor}_branch_eq_fwd', f'{MODEL_NAME}_{mut_factor}_branch_eq_bwd',
                    f'{MODEL_NAME}_{mut_factor}_branch_lc', f'{MODEL_NAME}_{mut_factor}_branch_lc_2']
    my_plot_only_bd(ax, mut_factor, runs_to_plot, bigHOM=True, HOM=True,
                    LC_fold_run_name=f'{MODEL_NAME}_{mut_factor}_branch_lc', LC_fold_label="UZ1")
    plot_helper.my_legend(ax, loc=[0.25, 0.42])
