Welcome to the ABE4662_MattandJennifer wiki!

import numpy as np
from scipy.integrate import odeint
import matplotlib.pyplot as plt
from numpy import linspace

#Assign variables
tmax = 1000     #max time: minutes
Smax = 1024     #max number of substrate

#Probability variables
P1 = 0.002      #single enzyme molecules will react with a single substrate molecule
P3 = 0.01       #ES compound will uncombined to S and E 
P4 = 0.95       #ES compound will remain combined 
P5 = 1-P4


#Concentration matrix E,S, ES, P initial values
state0 = [0.1,2,0,0]

#Variable Parameters
Ps = 1-(1-P1)**state0[2]
P2 = 1-Ps


def Enzymes(state,t):
        E = state[0]
        S = state[1]
        ES = state[2]
        P = state[3]
        
        Edt = P2*E + (P3+P5)*ES
        Sdt = P3*ES - Ps*E*S
        ESdt = Ps*E*S + P4*E*S
        Pdt = P5*ES
        return[Edt, Sdt, ESdt, Pdt]

t = np.arange(0,10,1) #to integrate the ode over time with dt = 1

state = odeint(Enzymes,state0,t)

#Plot graphs
plt.plot(t,state)
plt.xlabel('Time units', fontsize=15)
plt.ylabel('Concentrations', fontsize=15) 
plt.legend(('Enzyme', 'Substrate', 'ES', 'Product'))
plt.show()