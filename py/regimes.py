import brian2 as b2

from enum import Enum

class Regimes(Enum):
    HOPF = "hopf"
    SNIC = "snic"

ML_PARAMS_HOPF = {'I_app': 0*b2.uA/(b2.cm2), 
                'phi': 0.04*(1/b2.ms), 'g_Ca': 4.4*b2.msiemens/b2.cm2, 'v_3': 2*b2.mV, 'v_4': 30*b2.mV,
                'E_Ca': 120*b2.mV, 'E_K': -84*b2.mV, 'E_L': -60*b2.mV,
                'g_K': 8*b2.msiemens/(b2.cm2), 'g_L': 2*b2.msiemens/(b2.cm2),
                'v_1': -1.2*b2.mV, 'v_2': 18*b2.mV, 
                'C_m': 20*b2.ufarad / (b2.cm2)}

ML_PARAMS_SNIC = {'I_app': 0*b2.uA/(b2.cm2), 
                'phi': 0.067*(1/b2.ms), 'g_Ca': 4*b2.msiemens/b2.cm2, 'v_3': 12*b2.mV, 'v_4': 17.4*b2.mV,
                'E_Ca': 120*b2.mV, 'E_K': -84*b2.mV, 'E_L': -60*b2.mV,
                'g_K': 8*b2.msiemens/(b2.cm2), 'g_L': 2*b2.msiemens/(b2.cm2),
                'v_1': -1.2*b2.mV, 'v_2': 18*b2.mV, 
                'C_m': 20*b2.ufarad / (b2.cm2)}

ML_PARAMS_HOPF_AUTO = {'I_app': 0, 
                        'phi': 0.04, 'g_Ca': 4.4, 'v_3': 2, 'v_4': 30,
                        'E_Ca': 120, 'E_K': -84, 'E_L': -60,
                        'g_K': 8, 'g_L': 2,
                        'v_1': -1.2, 'v_2': 18, 
                        'C_m': 20}

ML_PARAMS_SNIC_AUTO = {'I_app': 0, 
                        'phi': 0.067, 'g_Ca': 4, 'v_3': 12, 'v_4': 17.4,
                        'E_Ca': 120, 'E_K': -84, 'E_L': -60,
                        'g_K': 8, 'g_L': 2,
                        'v_1': -1.2, 'v_2': 18, 
                        'C_m': 20}