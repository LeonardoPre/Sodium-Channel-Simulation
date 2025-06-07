from utils import auto_helper
import matplotlib.pyplot as plt
import os
import sys

# get the parent directory
parent_dir = os.path.abspath(os.path.join(os.getcwd(), '..'))
# add it to the system path
if parent_dir not in sys.path:
    sys.path.insert(0, parent_dir)
# now we can import modules from the parent directory


MODEL_NAME = "hodgkin_huxley"
MODEL_PATH = f"../../cfg/hodgkin_huxley/{MODEL_NAME}.json"
AUTODIR = f"../output/auto/{MODEL_NAME}/"


def plot_codim_2_bd_diagram(ax, directory, run_name, var_idxs, **kwargs):
    run = auto_helper.load_run(directory, run_name)
    for br in run:
        bd = br.toarray()
        par_1 = bd[var_idxs[0], :]
        par_2 = bd[var_idxs[1], :]
        l = ax.plot(par_1, par_2, **kwargs)
    return l


def do_plot_basic(ax):
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_hopf_fwd', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['HB'], label='Hopf')
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_fold', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['SN'], label='Fold')
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_lc_fold_fwd', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['LPC'], label='LC fold')
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_small_hom', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['HOM'], label='small HOM')
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_big_hom', var_idxs=[
                            0, 6], color="seagreen", label='big HOM')
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_snic', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['SNIC'], label='SNIC', lw=2.5)
    auto_helper.plot_one_special_point(
        ax, AUTODIR, 'branch_small_hom', 4, 'UZ1', 'SNL', label_legend="SNL", linewidth=2)
    auto_helper.plot_one_special_point(
        ax, AUTODIR, 'branch_big_hom', 4, 'UZ1', 'SNL', label_legend="SNL", linewidth=2)


def do_plot(ax):
    do_plot_basic(ax)
    ax.set_xlim([0, 21])
    ax.set_ylim([0.65, 0.9])
    ax.set_yticks([0.7, 0.8, 0.9])

    # inset
    inset_bounds = [0.35, 0.46, 0.65, 0.45]
    ax_inset = ax.inset_axes(inset_bounds)
    do_plot_basic(ax_inset)
    ax_inset.set_xlim([1.1, 1.9])
    ax_inset.set_ylim([0.72, 0.78])
    # ax_inset.set_xticks([])
    ax_inset.set_yticks([])

    ax.indicate_inset_zoom(inset_ax=ax_inset)
