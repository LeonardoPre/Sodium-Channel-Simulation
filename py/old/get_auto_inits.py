import auto
import utils.auto_helper as auto_helper
import utils.model_utils as model_utils
import os

MODEL_NAME = "wang_buzsaki_hu_mut_new"

# case = "wt"
case = "mutation"


if case == "wt":
    run = 0  # wild-type case (delta=0)
    label = 17

if case == "mutation":
    run = 1
    label = 21  # TODO

run_name = f'{MODEL_NAME}_{run}_branch_lc'
directory = "py/output/auto/cressmann/hopf"
# note: the files are stored in the cressman directory, although they are for the Wang-Buzsáki model (not where they should be)

var_names = ["v", "n", "h", "bis"]
with model_utils.temp_chdir(directory):
    run = auto.loadbd(run_name)[0]
    # check that the label is well chosen (near spike onset)
    print(f"run:\n {run}"+"\n\n\n")

    point = run(label)
    # print(f"point:\n {point}"+"\n\n\n")
    initial_condition = [point[var_name][0] for var_name in var_names]
    print(f"initial_condition:\n {initial_condition}")
    i_app_val = point["I_app"]  # print the applied current
    print(f"applied current:\n {i_app_val}")
