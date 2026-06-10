# -*- coding: utf-8 -*-
"""
Created on Sat Jan 20 14:32:28 2024

An example of using stacks. There is a single stack in the setup spead
between two terminals.

@author: Yuli
"""

import numpy as np
from Scattering.scatsetup import ScatteringSetup, random_symmetric_unitary_matrix, check_unitary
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
#compute first conductance
print("First:",Setup.conductance('Left','Right'))

M=400
for i in range(M):
    #adds a new scatterer
    Setup.add_scatterer_to_stack("Main", "Isa"+str(i),random_symmetric_unitary_matrix(N))
    print(str(i+2)+":",Setup.conductance('Left','Right'))
    check_unitary(Setup.ScatMatrix)