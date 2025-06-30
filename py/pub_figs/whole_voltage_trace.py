from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import seaborn as sns
import brian2 as b2


PALETTE = sns.color_palette("viridis", 5)

def voltage_trace(axes, solution_wt, solution_mut):
    
    # wild-type
    ax = axes[0]
    ax.plot(solution_wt["t"]/b2.second, solution_wt["v"]/b2.mV, color=PALETTE[0])

    ax.set_xticks([])
    ax.set_title("Wild-type")

    ax.spines[['bottom']].set_visible(False)  # Hide the bottom spine
    #introduce padding between the two plots

    # mutation
    ax = axes[1]
    ax.plot(solution_mut["t"]/b2.second, solution_mut["v"]/b2.mV, color=PALETTE[1])
    ax.set_title("Mutation", y=0.95 )
    # Add a red box around the mutation plot

    # Create a rectangle patch
    red_box = Rectangle((0.195, -90), 0.005, 135, color="red", fill=False, lw=2)
    red_box_2 = Rectangle((0.195, -90), 0.005, 140, color="red", fill=False, lw=2)
    axes[0].set_ylim(-95, 45)

    axes[0].add_patch(red_box)
    
    

    # Add the rectangle to the mutation plot
    axes[1].add_patch(red_box_2)
    for ax in axes:
        ax.set_xlim(0.15, 0.205)
        ax.spines[['right', 'top']].set_visible(False)