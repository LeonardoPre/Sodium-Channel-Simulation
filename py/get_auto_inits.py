import auto
import utils.auto_helper as auto_helper
import utils.model_utils as model_utils
run_name = "wang_no_mut_branch_lc"
directory = "output/auto/wang_buzsaki_hu/hopf"
var_names = ["i_app", "v", "n", "h", "bis"]
with model_utils.temp_chdir(directory):
    run = auto.loadbd(run_name)[0]
    print(f"run:\n {run}"+"\n\n\n")
    label = 17
    point = run(label)
    print(f"point:\n {point}"+"\n\n\n")
    #print(f"point:\n {point}"+"\n\n\n")
    initial_condition = [point[var_name][0] for var_name in var_names]
    print(f"initial_condition:\n {initial_condition}")
