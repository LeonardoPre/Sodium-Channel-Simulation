import auto
import numpy as np
import brian2 as b2
import matplotlib.pyplot as plt
import pickle as pickle
import autoutils
import copy
import os

import utils.auto_helper as auto_helper

from typing import Any
from pathlib import Path
from enum import Enum

from regimes import Regimes, ML_PARAMS_HOPF, ML_PARAMS_SNIC, ML_PARAMS_HOPF_AUTO, ML_PARAMS_SNIC_AUTO

#NOTE maybe all equations on
# steady state gating variables relations
M_INF: str = "(1/2*(1+tanh((v-v_1)/v_2)))"
N_INF: str = "(1/2*(1+tanh((v-v_3)/v_4)))"
# dependence of the potassium channels time constant (how fast they open/close) on the voltage
TAU_N: str = "(1/cosh((v-v_3)/(2*v_4)))"




class ModelML():
    #brian equations
    ml_eqs: str = """
        dv/dt = 1/C_m * (I_app - g_L * (v - E_L) - g_K * n * (v - E_K) - g_Ca * m_inf * (v - E_Ca)): volt
        dn/dt = phi * (n_inf - n) / tau_n : 1

        m_inf = 1/2*(1+tanh((v-v_1)/v_2)) : 1
        tau_n = 1/cosh((v-v_3)/(2*v_4)) : 1
        n_inf = 1/2*(1+tanh((v-v_3)/v_4)) : 1

        I_app: amp/metre**2
        C_m: farad/metre**2
        E_L: volt
        E_K: volt
        E_Ca: volt
        g_L: siemens/metre**2
        g_K: siemens/metre**2
        g_Ca: siemens/metre**2
        v_1: volt
        v_2: volt
        v_3: volt
        v_4: volt
        phi: 1/second
        """
    model_name = "ml"
    #auto_equations
    ml_eqs_auto = [
    f"1/C_m * (I_app - g_L * (v - E_L) - g_K * n * (v - E_K) - g_Ca * {M_INF} * (v - E_Ca))",
    f"phi * ({N_INF} - n) / {TAU_N}"]
        
    def __init__(self, regime: Enum, I_app, v_init: float|int,
                 n_init: float, duration: int|None = None,
                 output_dir: Path| None = None) -> None:
        self.regime = regime
        
        if regime == Regimes.HOPF:
            self.brian_params = ML_PARAMS_HOPF
            self.auto_params = ML_PARAMS_HOPF_AUTO
        elif regime == Regimes.SNIC:
            self.brian_params = ML_PARAMS_SNIC
            self.auto_params = ML_PARAMS_SNIC_AUTO
        else:
            raise ValueError("Regime not defined!")
        
        self.n_init = n_init
        self.v_init = v_init
        self.I_app = I_app
        self.inits = {'v': v_init, 'n': n_init}
        
        if duration == None:
            self.duration = 1 * b2.second 
        else:
            self.duration = duration

        if output_dir == None:
            self.output_dir = Path.cwd()
        else:
            self.output_dir = output_dir
        
        self.brian_dir = self.output_dir.joinpath("brian")
        self.brian_dir.mkdir(parents=True, exist_ok=True)
        self.auto_dir = self.output_dir.joinpath("auto")
        self.auto_dir.mkdir(parents=True, exist_ok=True)
        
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
    
    def generate_auto_files(self) -> tuple[dict[Any, str], dict[Any, str]]:
        os.chdir(self.auto_dir)
        unames, parnames = autoutils.writeFP(
            self.model_name, bifpar=self.auto_params, rhs=self.ml_eqs_auto,
            var=["v", "n"], bc=[], ic=[])
        os.chdir(self.output_dir)
        return unames, parnames
    
    
#TODO add auto to the class and maybe a better way for the equations