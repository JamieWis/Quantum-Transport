# -*- coding: utf-8 -*-
"""
Created on Sat Jan 20 14:32:28 2024

@author: Yuli
"""

import numpy as np
from Scattering.scatsetup import ScatteringSetup, random_symmetric_unitary_matrix
N=40

Setup=ScatteringSetup()
#adding stack
Setup.add_stack("Main",N)
# adding a random matrix to the stack
Setup.add_scatterer_to_stack("Main","First",random_symmetric_unitary_matrix(N))
#adding the terminals
Setup.add_terminal("Left")
Setup.add_terminal("Right")
#wiring the stack
Setup.connect_half_to_terminal("Left", 'Main', 'left')
Setup.connect_half_to_terminal("Right", 'Main', 'right')
#finish setup
Setup.finish_build()
#compute first conductance and fano fac
c,en=Setup.noise2term('Left','Right')
print("First:",c,en/c)

M=80
for i in range(M):
    Setup.add_scatterer_to_stack("Main", "Isa"+str(i),random_symmetric_unitary_matrix(N))
    c,en=Setup.noise2term('Left','Right')
    print(str(i+2)+":","{:.2f}".format(c),"{:.2f}".format(en/c))
#c,n=Setup.noises()
#print(c,n)
