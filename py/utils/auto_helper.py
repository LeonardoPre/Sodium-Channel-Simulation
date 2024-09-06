import os
import auto
from utils import model_utils

# function for loading bifurcation diagram
def load_run(directory, run_name):
    current_dir = os.getcwd()
    with model_utils.temp_chdir(directory):
        run = auto.loadbd(run_name)
    return run

# function for plotting bifurcation diagram
def plot_bd(ax, run_names, var_idx, directory ,index = 0, **kwargs):
    var_col = var_idx + 2  # column index of the variable we want to plot
    colors = {1: "k", 2: '#800080'}  # black and purple

    for idx, run_name in enumerate(run_names):
        run = load_run(directory, run_name)
        for br in run:
            stability_changes = br.stability()
            constants = br.c
            # equilibria (ips=1) or limit cycles (ips=2)
            ips = constants["IPS"]
            color = colors[ips]
            bd = br.toarray()  # bifurcation diagram as np array

            param = bd[0, :]
            var = bd[var_col, :]
            ind_prev = 0

            for ind in stability_changes:
                ind_abs = abs(ind)
                if ind < 0:
                    ax.plot(param[ind_prev:ind_abs], var[ind_prev:ind_abs], color=color,
                            linestyle='-', **kwargs)
                else:
                    ax.plot(param[ind_prev:ind_abs], var[ind_prev:ind_abs], color=color,
                            linestyle=':')
                if ips == 2:  # limit cycles
                    var_low = bd[index, :]
                    if ind < 0:
                        ax.plot(param[ind_prev:ind_abs], var_low[ind_prev:ind_abs],
                                color=color,
                                linestyle='-', **kwargs)
                    else:
                        ax.plot(param[ind_prev:ind_abs], var_low[ind_prev:ind_abs],
                                color=color,
                                linestyle=':', **kwargs)

                ind_prev = ind_abs - 1


colors_bif = {
    "PD": '#17becf',
    "LP": 'blue',
    "HB": '#ff7f0e',
    'TR': 'blue',
    'LP': '#d62728',
    "SN": '#1f77b4',
    "LPC": '#d62728',
    "BT": '#d62728',
    "Bautin": '#7f7f7f',
    "SNIC": '#2ca02c',
    "Homoclinic": "#8c564b",
    "HOM": "#8c564b",
    "SNL": "#e377c2",
    "EQ": 'k',
    "LC": '#800080'
}

def plot_special_points(ax, directory, run_names, var_idx, types):
    var_col = var_idx + 2
    for idx_type, this_type in enumerate(types):
        for idx_run, run_name in enumerate(run_names):
            run = load_run(directory, run_name)  # load bifurcation diagram
            special_points = run(this_type)
            for idx_point, point in enumerate(special_points):
                par_val = point.b['data'][0]
                var_val = point.b['data'][var_col]
                print(f"I={par_val}")
                if this_type == "LP":
                    this_type = "SN"
                ax.plot(par_val, var_val, '.', label=this_type,
                        color=colors_bif[this_type])

def plot_freq(ax, mod, run_names, color = "b",show_instable = False, **kwargs):
    for idx, run_name in enumerate(run_names):
        colors = {1: "k", 2: '#800080'}  # black and purple
        run = load_run(mod, run_name)  # load bifurcation diagram
        # run = auto.loadbd(run_name)  # load bifurcation diagram
        br = run[0]
        stability_changes = br.stability()
        constants = br.c
        ips = constants["IPS"]  # steady states or limit cycles
        #color = colors[ips]
        bd = br.toarray()  # bifurcation diagram as np array

        param = bd[0, :]
        var = bd[2, :]
        ind_prev = 0

        for ind in stability_changes:
            ind_abs = abs(ind)
            if ips == 2:
                var_low = bd[1, :]
                T = bd[-1, :]  # plot also frequency?
                f = 1000 / T
                if ind < 0:
                    ax.plot(param[ind_prev:ind_abs], f[ind_prev:ind_abs],
                            color=color,
                            linestyle='-', **kwargs)
                elif show_instable:
                    ax.plot(param[ind_prev:ind_abs], f[ind_prev:ind_abs],
                            color=color,
                            linestyle=':', **kwargs)

            ind_prev = ind_abs - 1