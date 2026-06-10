import matplotlib.pyplot as plt

import numpy as np
from scatsetup import ScatteringSetup, random_symmetric_unitary_matrix, check_unitary, symmetric_3_splitter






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
Setup.connect('three way splitter near terminal 0', 1, np.exp(0.0 + 0.0j),
              'three way splitter near terminal 1', 2, np.exp(0.0 + 0.0j))
Setup.connect('three way splitter near terminal 1', 1, np.exp(0.0 + 0.0j),
              'three way splitter near terminal 2', 2, np.exp(0.0 + 0.0j))
Setup.connect('three way splitter near terminal 2', 1, np.exp(0.0 + 0.0j),
              'three way splitter near terminal 0', 2, np.exp(0.0 + 0.0j))



Setup.finish_build()

# Calculate conductance

output = Setup.conductance("Terminal 0","Terminal 1")
print(output)
Terminals = ["Terminal 0", "Terminal 1", "Terminal 2", ]
for terminal1 in Terminals:
    for terminal2 in Terminals:
        output = Setup.conductance(terminal1,terminal2)
        print(f"The conductance value from {terminal1} to {terminal2} is {output}")