import os
import matplotlib.pyplot as plt
import model_utils
from utils import auto_helper
from contextlib import redirect_stdout
from json_auto_helper import generic_neuron_from_json, get_expressions_and_ss

MUT = "wang_MUT"
MODEL = "wang_no_MUT"

CONTDIR = "../figs/continuation"
AUTODIR = "output/auto/cressmann/hopf"

MODELNAME = "wang_buzsaki_hu_mut"
MODELPATH = f"/home/preuss/sodium_channel_mutations/cfg/wang/{MODELNAME}.json"

def plot():
    fig, ax = plt.subplots(figsize=(10, 10))
    MUT_runs = [f"{MUT}_branch_eq_fwd", f"{MUT}_branch_eq_bwd", f"{MUT}_branch_lc"]
    no_MUT_runs = [f"{MODEL}_branch_eq_fwd", f"{MODEL}_branch_eq_bwd", f"{MODEL}_branch_lc"]
    # runs_to_plot = ["branch_eq_fwd"]

    auto_helper.plot_bd(ax[0], MUT_runs, var_idx=0, directory=output_dir_auto, index = 1)
    auto_helper.plot_special_points(ax[0], output_dir_auto, MUT_runs, var_idx=0, types=["HB"])  # mark the Hopf bifurcation
    ax.set_xlabel(r"$I_{app}$ $(\mu A/cm^2)$", size = 15)
    ax.legend(*[*zip(*{l:h for h,l in zip(*ax.get_legend_handles_labels())}.items())][::-1])  # legend, without repetition
    ax.set_ylabel("V (mV)", size= 15)
    #ax.set_xlim([-20, 200])
    ax.figure.savefig(os.path.join("../figs/", "bifurcation_wang_i.png"))

if __name__ == "__main__":
    main_dir = os.getcwd()

    #allow latex rendering
    plt.rcParams.update({"text.usetex": True, "font.family": "Helvetica"})

    if not os.path.exists(CONTDIR):
        os.mkdir(CONTDIR)

    for step in range(1, 15):
        #change parameter
        with open("auto_stdout.txt", "w") as f:
            with redirect_stdout(f):
                fname_eq_fwd, fname_eq_bwd, fname_lc = model_utils.run_auto("I_app",
                                                                AUTODIR,
                                                                model = "wang_mut",
                                                                model_path = "../cfg/wang/wang_buzsaki_hu_mut.json",
                                                                bif_par_val="0*uA / (cm ** 2)")

        #run auto


        #plot
        plot()
        