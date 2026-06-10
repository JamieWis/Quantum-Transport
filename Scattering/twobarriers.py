# -*- coding: utf-8 -*-
"""
Created on Thu Oct  5 00:17:05 2023
An example of a simplest two-barrier scatterer.

@author: Yuli
"""
import numpy as np
from Scattering.scatsetup import ScatteringSetup, one_channel_scatterer
import matplotlib.pyplot as plt
def checking_conductance(T1,T2,phase):
    rLrR=(1-T1)*(1-T2)
    return(T1*T2/(1+rLrR-2*np.cos(2*phase)*np.sqrt(rLrR)))

TA=0.5
TB=0.5
chi=np.linspace(0,2*np.pi,num = 100)
factor=np.exp(1j*chi)
TwoBarriers=ScatteringSetup()
TwoBarriers.add_one('A',one_channel_scatterer(TA))
TwoBarriers.add_one('B',one_channel_scatterer(TB))
TwoBarriers.connect('A',1, factor[0], 'B',0, factor[0] )
TwoBarriers.add_terminal('Left', liste=[['A',0]])
TwoBarriers.add_terminal('Right', liste=[['B',1]])
TwoBarriers.finish_build()
conds=[]
for i in range(len(chi)):
    TwoBarriers.change_phase_factor('in', 'A', 1, factor[i])
    TwoBarriers.change_phase_factor('in', 'B', 0, factor[i])
    TwoBarriers.recompute()
    #print(TwoBarriers.conductance('Left','Right'),checking_conductance(TA,TB,chi[i])) was checked
    conds.append(TwoBarriers.conductance('Left','Right'))

plt.plot(chi,conds)