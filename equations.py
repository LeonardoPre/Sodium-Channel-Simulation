equations = '''
C*dv/dt = I_Na + I_K + I_Cl
dn/dt = psi*(alpha_n*(1-n)-beta_n*n)
dh/dt = psi*((h_inf - h)/tau_h)
dCa_i/dt = -0.002*(mM*cm2/ncoulomb)*g_Ca*(v-V_Ca)/(1+exp((-1*(v+25*mV))/(2.5*mV))) -  Ca_i/tau_Ca
dK_o/dt = -0.33*(mM*cm2/ucoulomb) * I_K + 0.001* (-2.0 * my_beta * I_pump- I_glia - I_diff)
dNa_i/dt = 0.33*(mM*cm2/ucoulomb)*(I_Na/my_beta)- 0.001 *(3 * I_pump)

Na_i = 15.5 * mM
n = 0.08553
h = 0.96859
Ca_i = 0.0 * mM
K_o = 7.8 * mM
v = -50 * mV

m_inf = alpha_m/(alpha_m+beta_m)
alpha_m = 0.1*(v/mV + 30)/(1 - exp(-0.1*(v + 30 * mV)/mV))
beta_m = 4*exp(-(v+55 * mV) / (18 * mV))
alpha_n = 0.01*(v/mV + 34)/(1-exp(-0.1*(v + 34 * mV)/mV))
beta_n = 0.125*exp(-(v+44*mV)/(80*mV))
alpha_h = 0.07*exp(-(v+30*mV)/(20*mV))
beta_h = 1/(1+exp(-0.1*(v+14*mV)/mV))
I_Na = -g_Na* (m_inf**3)*h*(v - V_Na)-g_NaL*(v-V_Na)
I_K = -(g_K*(n**4)+(g_AHP*Ca_i)/(1*mM+Ca_i))*(v-V_K)-g_KL*(v-V_K)
I_Cl = -g_ClL*(v-V_Cl)
I_pump = (rho/(1.0+exp((25.0*mM-Na_i)/(3.0*mM)))*(1.0/(1.0+exp(5.5-K_o/mM))))
I_glia = G_glia/(1.0+ exp((18*mM-K_o)/(2.5*mM)))
I_diff = epsilon*(K_o - k_oinf)
V_Na = 26.64*log(Na_o/Na_i) * mV
V_K = 26.64*log(K_o/K_i) * mV
V_Cl = 26.64*log(Cl_i/Cl_o) * mV
K_i = 158.0 * mM - Na_i
Na_o = 144.0 * mM - my_beta*(Na_i - 18*mM)
h_inf = alpha_h/(alpha_h+beta_h)
tau_h = 1/(alpha_h+beta_h)*0.95 + 0.05



'''


