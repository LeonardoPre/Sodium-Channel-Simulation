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


def plot_bd(ax, run_names, var_idx, directory, index=0, **kwargs):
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
                    # ax.scatter(param[ind_prev:ind_abs],
                    #            var[ind_prev:ind_abs], color="blue")
                else:
                    ax.plot(param[ind_prev:ind_abs], var[ind_prev:ind_abs], color=color,
                            linestyle=':', **kwargs)
                    # ax.scatter(param[ind_prev:ind_abs],
                    #            var[ind_prev:ind_abs], color="red")
                if ips == 2:  # limit cycles
                    var_low = bd[index, :]
                    if ind < 0:
                        ax.plot(param[ind_prev:ind_abs], var_low[ind_prev:ind_abs],
                                color=color,
                                linestyle='-', **kwargs)
                        # ax.scatter(param[ind_prev:ind_abs], var_low[ind_prev:ind_abs],
                        #            color="blue")
                    else:
                        ax.plot(param[ind_prev:ind_abs], var_low[ind_prev:ind_abs],
                                color=color,
                                linestyle=':', **kwargs)
                        # ax.scatter(param[ind_prev:ind_abs], var_low[ind_prev:ind_abs],
                        #            color="red")

                ind_prev = ind_abs - 1


def plot_bd_fix_issue_wrong_stability(ax, run_name, var_idx, directory, LC_fold_label, index=0, **kwargs):
    var_col = var_idx + 2  # column index of the variable we want to plot
    colors = {1: "k", 2: '#800080'}  # black and purple

    run = load_run(directory, run_name)
    point = run(LC_fold_label)
    var_val = point.b['data'][var_col]

    for br in run:
        constants = br.c
        ips = constants["IPS"]
        color = colors[ips]
        bd = br.toarray()  # bifurcation diagram as np array

        param = bd[0, :]
        var = bd[var_col, :]

        ax.plot(param[var > var_val], var[var > var_val],
                color=color,
                linestyle='-', **kwargs)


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
    # "SNIC": '#e377c2',
    "SNIC": 'C6',
    "Homoclinic": "#8c564b",
    "HOM": "#8c564b",
    # "SNL": "#e377c2",
    "SNL": "k",
    "EQ": 'k',
    "LC": '#800080',
    "big HOM": "green",

}


def plot_snic_two_snl(ax, directory, run_name_sn, var_idx, par_1_min, par_1_max, par_2_min, par_2_max, **kwargs):

    run = load_run(directory, run_name_sn)
    for br in run:
        bd = br.toarray()
        col_idx = var_idx + 2
        print(col_idx)
        par_1 = bd[0, :]
        print(min(par_1))
        print(max(par_1))
        par_2 = bd[col_idx, :]
        print(min(par_2))
        print(max(par_2))

        # just keep snic
        par_2 = par_2[(par_1 > par_1_min) & (par_1 < par_1_max)]
        par_1 = par_1[(par_1 > par_1_min) & (par_1 < par_1_max)]

        par_1 = par_1[(par_2 > par_2_min) & (par_2 < par_2_max)]
        par_2 = par_2[(par_2 > par_2_min) & (par_2 < par_2_max)]

        # # to plot until SNL
        # par_1 = np.append(par_1, snl["I_app"]/(b2.uA/b2.cm2))
        # par_2 = np.append(par_2, snl["K_o"]/b2.mM)

        l = ax.plot(par_1, par_2, **kwargs)
    return l


def plot_special_points(ax, directory, run_names, var_idx, types, **kwargs):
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
                        color=colors_bif[this_type], **kwargs)


def plot_one_special_point(ax, directory, run_name, var_idx, label_auto, label, my_s=10, label_legend=None, print_val=False, zorder=100, **kwargs):
    if label_legend is None:
        label_legend = label
    var_col = var_idx + 2
    run = load_run(directory, run_name)  # load bifurcation diagram
    point = run(label_auto)
    par_val = point.b['data'][0]
    var_val = point.b['data'][var_col]
    if print_val:
        print(f"{label_auto}: Param= {par_val}, variable= {var_val}")
    line = ax.scatter(par_val, var_val, label=label_legend,
                      color=colors_bif[label], s=my_s, zorder=zorder, **kwargs)
    print(directory)
    return line


def plot_freq(ax, mod, run_names, color="b", show_instable=False, linestyle_instable=":", **kwargs):
    for idx, run_name in enumerate(run_names):
        colors = {1: "k", 2: '#800080'}  # black and purple
        run = load_run(mod, run_name)  # load bifurcation diagram
        # run = auto.loadbd(run_name)  # load bifurcation diagram
        br = run[0]
        stability_changes = br.stability()
        constants = br.c
        ips = constants["IPS"]  # steady states or limit cycles
        # color = colors[ips]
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
                            linestyle=linestyle_instable, **kwargs)

            ind_prev = ind_abs - 1
