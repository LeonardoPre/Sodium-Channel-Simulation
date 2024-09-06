#!/usr/bin/env python3
import os
import utils.model_utils as model_utils
import auto
import json
import numpy as np

import matplotlib.pyplot as plt

from utils import auto_helper
from contextlib import redirect_stdout
from json_auto_helper import generic_neuron_from_json, get_expressions_and_ss
import glob

MUT = "wang_MUT"
MODEL = "wang_no_mut"

CONTDIR = "../figs/single_mut"
AUTODIR = "output/auto/cressmann/hopf"

MODEL_NAME = "wang_buzsaki_hu_mut"
MODEL_PATH = f"/home/preuss/sodium_channel_mutations/cfg/wang/{MODEL_NAME}.json"
PARCHANGE_MOD = f"/home/preuss/sodium_channel_mutations/cfg/wang/{MODEL_NAME}_parchange.json"

def plot(run):
    fig, ax = plt.subplots(figsize=(10, 10))
    print(os.getcwd())
    runs_to_plot = [f'{MODEL_NAME}_{run}_branch_eq_fwd', f'{MODEL_NAME}_{run}_branch_eq_bwd', f'{MODEL_NAME}_{run}_branch_lc_2']
    auto_helper.plot_bd(ax, runs_to_plot, var_idx=0, directory=AUTODIR, index = 1)
    auto_helper.plot_special_points(ax, AUTODIR, runs_to_plot, var_idx=0, types=["HB"])  # mark the Hopf bifurcation
    ax.set_xlabel(r"$I_{app}$ $(\mu A/cm^2)$", size = 15)
    ax.legend(*[*zip(*{l:h for h,l in zip(*ax.get_legend_handles_labels())}.items())][::-1])  # legend, without repetition
    ax.set_ylabel("V (mV)", size= 15)
    
    print(f"Saving to {os.path.realpath(os.path.join(CONTDIR, f'bifurcation_wang_{run}.png'))}")
    ax.figure.savefig(os.path.join(CONTDIR, f"bifurcation_wang_{run}.png"))

if __name__ == "__main__":
    os.chdir("py")
    main_dir = os.getcwd()

    #allow latex rendering
    plt.rcParams.update({"text.usetex": True, "font.family": "Helvetica"})

    if not os.path.exists(CONTDIR):
        os.mkdir(CONTDIR)

    bif_par = "I_app"
    bif_par_val = "0.0*uA / (cm**2)"

    step = 0.22

    
    step = round(step, 2) 
    print(f"{step}")
    
    print(f"\nStep {step}\n")

    # change parameter in json file

    with open(MODEL_PATH, "r") as json_file: 
        model_json = json.load(json_file)
        model_json["parameters"]["mut_fac"] = f"{step}"
    
    with open(PARCHANGE_MOD, "w") as json_file:
        json.dump(model_json, json_file, indent=4)
    
    unames, parnames, inits_for_auto, params_auto_bif = model_utils.create_autofiles(PARCHANGE_MOD, bif_par, AUTODIR, {bif_par: bif_par_val})

    fname_eq_fwd = f'{MODEL_NAME}_{step}_branch_eq_fwd'
    fname_eq_bwd = f'{MODEL_NAME}_{step}_branch_eq_bwd'
    fname_lc_1 = f'{MODEL_NAME}_{step}_branch_lc_1'
    fname_lc_2 = f'{MODEL_NAME}_{step}_branch_lc_2'


    try:
        with model_utils.temp_chdir(AUTODIR):
            
            
            print("forward\n")
            branch_eq_fwd = auto.run(inits_for_auto, PAR = params_auto_bif,
                                    e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
                                    ICP=[bif_par],
                                    ILP=1,
                                    NMX=10000,
                                    NPR=1000)
            auto.sv(branch_eq_fwd, fname_eq_fwd)
            print("\n")
            print("backward\n")
            branch_eq_bwd = auto.run(inits_for_auto, PAR = params_auto_bif,
                                    e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
                                    DS="-",
                                    ICP=[bif_par],
                                    ILP=1,
                                    NMX=10000,
                                    NPR=100,
                                    UZSTOP={1: 0})
            auto.sv(branch_eq_bwd, fname_eq_bwd)
            print("\nLimit cycles\n")
            #branch of limit cycles: start from the Hopf bifurcation
            #important AUTO parameters here are: IRS, ICP, IPS and IPLT."K_i": "158.0 * mM - Na_i",
            branch_lc = auto.run(s=fname_eq_fwd, IRS='HB2',
                                e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
                                ICP=[bif_par, 'period'], IPS=2, IPLT=-1,
                                NTST=300, DS=0.1,
                                ILP=1,
                                NMX=10000, 
                                NPR=1000, STOP="LP23")

            auto.sv(branch_lc, fname_lc_1)

            print("\nLimit cycles HB1\n")
            branch_lc_2 = auto.run(s=fname_eq_fwd, IRS='HB1',
                                e=f"wang_{bif_par}", c=f"wang_{bif_par}", parnames=parnames, unames=unames,
                                ICP=[bif_par, 'period'], IPS=2, IPLT=-1, 
                                NTST=300, DS=0.1,
                                ILP=1,
                                NMX=10000, 
                                NPR=1000, STOP="LP23", UZSTOP={1: 0})
            auto.sv(branch_lc_2, fname_lc_2)
    except Exception as e:
        print(e)
        
    plot(step)
        