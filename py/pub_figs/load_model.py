import json
import brianutils

import brian2 as b2

from functools import cached_property

b2.defaultclock.dt = 0.001*b2.ms  # time step for the numerical solver TODO: adapt this if needed
DURATION = 0.2*b2.second

class Model:
    

    def __init__(self, eqs, params, inits):
        self.eqs = eqs
        self.params = params
        self.inits = inits

    
    @staticmethod
    def load_model(model_name):
        path = f"../../cfg/wang/{model_name}.json"

        with open(path, "r") as mp:
            model = json.load(mp)

        # parameters
        params = model['parameters']
        param_names = list(params.keys())

        # initial conditions
        inits = model['init_states']
        eqs = brianutils.load_model(model, param_names)
        
        functions = model['functions']
        
        eqs += b2.Equations("v_shifted = " + functions["v_shifted"]+" : volt")
        eqs += b2.Equations("alpha_h = " + functions["alpha_h"]+" : Hz")
        eqs += b2.Equations("alpha_h_tau = " + functions["alpha_h_tau"]+" : Hz")
        eqs += b2.Equations("beta_h = " + functions["beta_h"]+" : Hz")
        eqs += b2.Equations("beta_h_tau = " + functions["beta_h_tau"]+" : Hz")
        eqs += b2.Equations("tau_h = " + functions["tau_h"]+" : second")

        eqs += b2.Equations("I_Na = "+functions["I_Na"] + ": amp/meter**2")
        eqs += b2.Equations("I_K = "+functions["I_K"] + ": amp/meter**2")
        eqs += b2.Equations("m_inf = "+functions["m_inf"] + ": 1")
        eqs += b2.Equations("alpha_m = "+functions["alpha_m"] + ": meter**2 * kilogram * second**-4 * ampere**-1")
        eqs += b2.Equations("beta_m = "+functions["beta_m"] + ": meter**2 * kilogram * second**-4 * ampere**-1")
        eqs += b2.Equations("q_m = "+functions["q_m"] + ": 1")
        eqs += b2.Equations("q_h = "+functions["q_h"] + ": 1")
        eqs += b2.Equations("q_n = "+functions["q_n"] + ": 1")
        return Model(eqs, params, inits)
    
    
    def _get_solution(self, mut_fac):
        self.params["mut_fac"] = mut_fac
        my_neuron = b2.NeuronGroup(1, self.eqs, method="rk4")  # define neuron group
        my_neuron.set_states(self.inits)  # set initial conditions
        my_neuron.set_states(self.params)  # set parameter values
        state_monitor = b2.StateMonitor(my_neuron, ["n", "h", "v", "bis", "I_Na", "I_K"], record=True) # define the state monitor

        network = b2.Network() 
        network.add(my_neuron, state_monitor)
        network.run(DURATION)  # run the simulation

        solution_wt = state_monitor.get_states()
        return solution_wt
    
    @cached_property
    def solution_wt(self):
        return self._get_solution(0)
    
    @cached_property
    def solution_mut(self):
        return self._get_solution(1)


