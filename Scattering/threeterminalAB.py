import matplotlib.pyplot as plt

import numpy as np
from Scattering.scatsetup import ScatteringSetup, random_symmetric_unitary_matrix, check_unitary, symmetric_3_splitter





def create_setup(dynamical_phases, AB_phase):
    Setup=ScatteringSetup()

    symmetric_3_splitter_matrix = symmetric_3_splitter( 0.5)

    Setup.add_terminal("Terminal 0")
    Setup.add_terminal("Terminal 1")
    Setup.add_terminal("Terminal 2")

    Setup.add_one('three way splitter near terminal 0', symmetric_3_splitter_matrix)
    Setup.add_one('three way splitter near terminal 1', symmetric_3_splitter_matrix)
    Setup.add_one('three way splitter near terminal 2', symmetric_3_splitter_matrix)


    #######  connect each element with a channel
    # Setup.connect("Terminal 0", 0, 0.0,
    #               'three way splitter near terminal 0', 0, 0.0)
    # Setup.connect("Terminal 1", 0, 0.0,
    #               'three way splitter near terminal 1', 0, 0.0)
    # Setup.connect("Terminal 2", 0, 0.0,
    #               'three way splitter near terminal 2', 0, 0.0)
    Setup.connect_half_to_terminal("Terminal 0", "three way splitter near terminal 0", "left")
    Setup.connect_half_to_terminal("Terminal 1", "three way splitter near terminal 1", "left")
    Setup.connect_half_to_terminal("Terminal 2", "three way splitter near terminal 2", "left")

    ####### AB connections
    Setup.connect('three way splitter near terminal 0', 1, np.exp(1.0j*(dynamical_phases[0] + AB_phase/3)),
                'three way splitter near terminal 1', 2, np.exp(1.0j*(dynamical_phases[0] - AB_phase/3)))
    Setup.connect('three way splitter near terminal 1', 1, np.exp(1.0j*(dynamical_phases[1] + AB_phase/3)),
                'three way splitter near terminal 2', 2, np.exp(1.0j*(dynamical_phases[1] - AB_phase/3)))
    Setup.connect('three way splitter near terminal 2', 1, np.exp(1.0j*(dynamical_phases[2] + AB_phase/3)),
                'three way splitter near terminal 0', 2, np.exp(1.0j*(dynamical_phases[2] - AB_phase/3)))

    Setup.finish_build()
    return Setup


def calculate_conductance(Setup):
    Terminals = ["Terminal 0", "Terminal 1", "Terminal 2"]
    conductance_matrix = np.zeros((3, 3), dtype=float)

    for terminal1 in Terminals:
        for terminal2 in Terminals:
            conductance_matrix[Terminals.index(terminal1), Terminals.index(terminal2)] = Setup.conductance(terminal1, terminal2)
    return conductance_matrix
