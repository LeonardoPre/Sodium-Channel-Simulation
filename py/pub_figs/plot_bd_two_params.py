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


def plot_codim_2_bd_diagram(ax, directory, run_name, var_idxs, **kwargs):
    run = auto_helper.load_run(directory, run_name)
    for br in run:
        bd = br.toarray()
        par_1 = bd[var_idxs[0], :]
        par_2 = bd[var_idxs[1], :]
        # ax.plot(par_1, par_2, label=label, color=colors_bif[label])
        l = ax.plot(par_1, par_2, **kwargs)
    return l


def do_plot(ax):
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_fold_fwd', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['SN'], label='Fold')
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_hopf_fwd', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['HB'], label='Hopf')

    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_lc_fold_fwd', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['LPC'], label='LC fold')

    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_big_hom', var_idxs=[
                            0, 6], color="seagreen", label='big HOM')
    plot_codim_2_bd_diagram(ax, directory=AUTODIR, run_name='branch_small_hom', var_idxs=[
                            0, 6], color=auto_helper.colors_bif['HOM'], label='small HOM')

    auto_helper.plot_snic_two_snl(ax, AUTODIR, "branch_fold_fwd",
                                  4, 1.1, 1.22, 0.229, 0.235, color="C6", label="SNIC")
    auto_helper.plot_snic_two_snl(
        ax, AUTODIR, "branch_fold_fwd", 4, 1.1, 1.22, 0.229, 0.235, color="C6", lw=2.5)

    auto_helper.plot_one_special_point(
        ax, AUTODIR, 'branch_small_hom', 4, 'MX1', 'SNL', label_legend="SNL", linewidth=2)
    auto_helper.plot_one_special_point(
        ax, AUTODIR, 'branch_lc_fold_fwd', 4, 'MX1', 'SNL', label_legend="SNL", lw=2)

    ax.set_xlim([0.9, 2.5])
    ax.set_ylim([0.16, 0.37])
    ax.set_yticks([0.2, 0.25, 0.3, 0.35])
    ax.set_xticks([1, 1.5, 2, 2.5])
    ax.legend(
        *[*zip(*{l: h for h, l in zip(*ax.get_legend_handles_labels())}.items())][::-1], frameon=0)

    # show intermediate cases
    ax.axhline(y=0.22, color="gray", linestyle=':', zorder=-10, xmax=0.75)
    ax.axhline(y=0.232, color="gray", linestyle=':', zorder=-10, xmax=0.75)
    ax.axhline(y=0.24, color="gray", linestyle=':', zorder=-10, xmax=0.75)
    plot_helper.annotate_blended(ax, r"$\lambda=0.22$", [
        0.75, 0.22], xtrans=ax.transAxes, ytrans=ax.transData, verticalalignment='center', fontsize=9)
    plot_helper.annotate_blended(ax, r"$\lambda=0.232$", [
        0.75, 0.232], xtrans=ax.transAxes, ytrans=ax.transData, verticalalignment='center', fontsize=9)
    plot_helper.annotate_blended(ax, r"$\lambda=0.24$", [
        0.75, 0.24], xtrans=ax.transAxes, ytrans=ax.transData, verticalalignment='center', fontsize=9)
