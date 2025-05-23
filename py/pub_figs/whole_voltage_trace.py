from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt

import brian2 as b2




def voltage_trace(axes, solution_wt, solution_mut):
    
    # wild-type
    ax = axes[0]
    ax.plot(solution_wt["t"]/b2.second, solution_wt["v"]/b2.mV, color="k")

    ax.set_title("Wild-type")
    #introduce padding between the two plots

    # mutation
    ax = axes[1]
    ax.plot(solution_mut["t"]/b2.second, solution_mut["v"]/b2.mV, color="k")
    ax.set_title("Mutation")
    # Add a red box around the mutation plot

    # Create a rectangle patch
    red_box = Rectangle((0.082, -90), 0.011, 135, color="red", fill=False, lw=2)
    red_box_2 = Rectangle((0.09, -90), 0.011, 140, color="red", fill=False, lw=2)
    axes[0].set_ylim(-95, 45)

    axes[0].add_patch(red_box)

    # Add the rectangle to the mutation plot
    axes[1].add_patch(red_box_2)