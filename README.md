
## Project overview
Nothing written in stone, this is just a sketch.

### Preparation

- Nonlinear dynamical systems: book by Steven Strogatz. Recorded lectures of this guy on Youtube https://www.youtube.com/playlist?list=PLbN57C5Zdl6j_qJA-pARJnKsmROzPnO9V (not everything is needed for the project).
- Conductance-based neuron models: chapter 2 of book by Stephen Coombes and Kyle Wedgwood.
- Different spike onset scenarios, with the example of the Morris-Lecar model: chapter 4 of book by Bard Ermentrout and David Terman and corresponding notebooks (for now just Hopf and SNIC cases).


### Step 1: the model by Cressman et al.

- Developing little framework to: load a model, maybe change some parameter values, run and plot simulations, compute and plot bifurcation diagrams. Does not have to be fancy, just something practical enough.
- Starting to read paper by Cressman et al. "The influence of sodium and potassium dynamics on excitability, seizures, and the stability of persistent states: I. Single neuron dynamics" (2009).
- Implementing the two versions of their model: the full model (6-dimensional, equations 1 to 5) and the reduced model (2-dimensional, equations 2 to 5 + averaged currents in Appendix). Using json files or whatever seems convenient. Maybe useful: their implementation in the ModelDB database: https://modeldb.science/136773?tab=2. Note: the paper has a few typos, see explanation in https://modeldb.science/136773?tab=2&file=CressmanEtAl2009/Cressman_et_al_JCNS_1_reducedmodel.ode.
- Sanity check: reproducing Figure 1 (simulation of both full and reduced models, e.g. with Brian).
- Sanity check: reproduce one of the bifurcation diagram of the reduced model, for example the one of Figure 2.


### Step 2: effect of the mutation on potassium dynamics

- Reading about the mutation.
- Deciding how to implement the mutation in the model by Cressman et al.
- Bifurcation diagram of reduced system for the extracellular potassium concentration, with respect to a parameter representing the mutation.
- Choice of neuron model?



## How to use

1. Clone this repository.
2. Install AUTO-07p by following instructions 1. to 3. of [this repository](https://itbgit.biologie.hu-berlin.de/compneurophys_pub/course_work/auto_tutorial_2023).
3. Create a virtual python environment with the necessary packages.
```commandline
conda env create -f environment.yml
```
If you need to update this environment, use:
```commandline
conda env update -f environment.yml
```
4. Work from an IDE (e.g. Visual Studio Code), or activate the environment and start the jupyter notebook server.
```commandline
conda activate neuronal_dynamics
jupyter notebook
```
