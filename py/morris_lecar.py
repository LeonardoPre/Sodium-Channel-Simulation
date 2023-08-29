from __future__ import annotations

import auto
import numpy as np
import brian2 as b2
import matplotlib.pyplot as plt
import pickle as pickle
import autoutils
import json
import os
import brianutils

import utils.auto_helper as auto_helper

from typing import Any
from pathlib import Path
from enum import Enum
from contextlib import contextmanager

I_APP_STR: str = "I_app"

from regimes import Regimes, ML_PARAMS_HOPF, ML_PARAMS_SNIC, ML_PARAMS_HOPF_AUTO, ML_PARAMS_SNIC_AUTO
from json_auto_helper import generic_neuron_from_json, get_expressions_and_ss
class ModelML():
    model_name = "ml"
    def __init__(self, regime: Enum, I_app,
                 model_json_path: Path,
                 neuron_snap: generic_neuron_from_json,
                 duration: int|None = None,
                 output_dir: Path| None = None, 
                 I_app_val_rest: float|int = 60) -> None:
        self.regime = regime

        if output_dir == None:
            self.output_dir = Path.cwd()
        else:
            self.output_dir = output_dir
        
        self.brian_dir = self.output_dir.joinpath("brian")
        self.brian_dir.mkdir(parents=True, exist_ok=True)
        self.auto_dir = self.output_dir.joinpath("auto")
        self.auto_dir.mkdir(parents=True, exist_ok=True)

        
        #loading for brian
        with open(model_json_path) as j:
            self.model = json.load(j)
        
        self.brian_params = self.model['init_states']
        self.param_names = list(self.params.keys())
        self.inits: dict[str, float|int] = self.model['init_states']
        self.brian_eqs = eqs = brianutils.load_model(self.model, self.param_names)
        
        
        #attributes needed for auto
        self.neuron_snap = neuron_snap
        
        self.brian_params = generic_neuron_from_json(model_json_path)
        
        self.params_bif = {I_APP_STR: f'{str(I_app_val_rest)}*uA/cm2'}  # parameters with respect to which we want to do continuation (here just applied current)
        self.params_auto_bif = {I_APP_STR: I_app_val_rest}  # bifurcation parameters for auto (without physical units)

        
        self.n_init = self.inits['n']
        self.v_init = self.inits['v']
        self.I_app = I_app
        var, rhs, spike_criterion, jac, inits_for_auto = get_expressions_and_ss(
            neuron_snap, self.params_bif, self.params_auto_bif, self.str_I_app)

        with cwd(self.auto_dir):
            self.unames, self.parnames = autoutils.writeFP(
                self.model_name, bifpar=self.params_auto_bif,
                rhs=rhs, var=var, bc=[], ic=[])
        
        if duration == None:
            self.duration = 1 * b2.second 
        else:
            self.duration = duration
    
    #TODO change both at the same time  
    @property
    def n_init(self):
        return self._n_init
    
    @n_init.setter
    def n_init(self, value):
        self.n_init = value 
    
    @property
    def v_init(self):
        return self._v_init
    
    @n_init.setter
    def v_init(self, value):
        self.v_init = value*b2.mV    
    
    def generate_file_path(self):
        filename: str = (f"simu_I_app_{self.I_app/(b2.uA/b2.cm2):.5g}_C_m_"
                        f"{self.regime_params['C_m']/(b2.ufarad / (b2.cm2))}_phi_"
                        f"{self.regime_params['phi']/(1/b2.ms)}"
                        f"_v_init_{self.n_init/b2.mV}_n_init_{self.n_init}.pickle")
        path = self.output_dir.joinpath(self.regime, filename)
        return path  
        
    def run_simu(self, duration, **kwargs) -> None:
        my_neuron = b2.NeuronGroup(1, self.ml_eqs, method="rk4")  # define neuron group
        my_neuron.set_states(self.inits)  # set initial conditions
        my_neuron.set_states(self.regime_params)  # set parameter values

        my_neuron.I_app = self.I_app  # set the applied current

        state_monitor = b2.StateMonitor(my_neuron, ['v', 'n'], record=True, **kwargs) # define the state monitor

        network = b2.Network() 
        network.add(my_neuron, state_monitor)

        network.run(duration)  # run the simulation

        solution = state_monitor.get_states()  # get the solution

        # save solution
        filename = self._generate_filename()

        pickle.dump(solution, open(filename, 'wb'))
    
    def plot_simu(self, axes):

        # load solution
        filename = self.generate_filename()
        solution = pickle.load(open(filename, 'rb'))

        # plot v as a function of time
        ax = axes[0]
        ax.plot(solution['t']/b2.ms, solution['v']/b2.mV)
        ax.set_ylabel("v (mV)")
        ax.set_title(f"I_app = {self.I_app}")
        ax.set_ylim([-70, 50])

        # plot n as a function of time
        ax = axes[1]
        ax.plot(solution['t']/b2.ms, solution['n'])
        ax.set_xlabel("Time (ms)")
        ax.set_ylabel("n")
        ax.set_ylim([0, 0.6])
    
    def _compute_v_nullcline(self, v):
        params = self.regime_params
        return (self.I_app - params['g_L'] * (v - params['E_L']) - \
            params['g_Ca']* (1/2*(1+np.tanh((v-params['v_1'])/params['v_2']))) * \
            (v - params['E_Ca']) ) / (params['g_K'] * (v - params['E_K']))
    
    def _compute_n_nullcline(self, v):
        return 1/2*(1+np.tanh((v-self.regime_params['v_3'])/self.regime_params['v_4']))
    
    def plot_nullclines(self, ax):
        v_vals = np.linspace(-80, 100, 1000) * b2.mV
        ax.plot(v_vals/b2.mV, self._compute_v_nullcline(v_vals),
                color="black")
        ax.plot(v_vals/b2.mV, self._compute_n_nullcline(v_vals),
                color="black")

        ax.set_xlim([-70, 50])
        ax.set_ylim([0, 0.6])

        ax.set_title(f"I_app = {self.I_app_val}")
        ax.set_xlabel("v (mV)")
        ax.set_ylabel("n")
    
    def plot_traj_in_pp(self, ax, **kwargs):
        # load solution
        filename = self. generate_file_path()    
        solution = pickle.load(open(filename, 'rb'))

        # plot trajectory
        ax.plot(solution['v']/b2.mV, solution['n'], **kwargs)
    
    #TODO add plotting for auto
    
@contextmanager
def cwd(path: Path):
    """
    contextmanager for directory, when leaving returns to initial directory.
    Similar to "cd -"

    Args:
        path (Path): path to dir
    """
    oldpwd = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(oldpwd)