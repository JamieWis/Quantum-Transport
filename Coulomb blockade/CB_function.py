# import stuff
import numpy as np
from CBSetup import CBSetup
from myutils import printall  # for writting data to a file
import matplotlib.pyplot as plt

#### Make SET

def create_single_SET():
    Setup = CBSetup()
    Setup.temperature = 0.01

    Setup.add_island("SET island above")

    Setup.add_lead("plus v/2 side lead")
    Setup.add_lead("minus v/2 side lead")

    Setup.add_gate("gate lead of SET", "SET island above", 0.0001)

    ########### Connect

    Setup.add_junctionBIL("left of SET", "SET island above", "plus v/2 side lead", 1.0, 0.9)
    Setup.add_junctionBIL("right of SET", "SET island above", "minus v/2 side lead", 1.0, 0.9)

    Setup.finish()
    return Setup


def create_chain_SET(connection):
    Setup = CBSetup()
    Setup.temperature = 0.01

    #above island
    Setup.add_island("SET island above")

    Setup.add_lead("plus v/2 side lead")
    Setup.add_lead("minus v/2 side lead")

    Setup.add_gate("gate lead of SET", "SET island above", 0.0001)

    #chain islands
    Setup.add_island("SET island 0")
    Setup.add_island("SET island 1")
    Setup.add_island("SET island 2")
    Setup.add_island("SET island 3")

    Setup.add_lead("left chain lead")
    Setup.add_lead("right chain lead")

    Setup.add_gate("gate SET 0", "SET island 0", 0.25)
    Setup.add_gate("gate SET 1", "SET island 1", 0.25)
    Setup.add_gate("gate SET 2", "SET island 2", 0.25)
    Setup.add_gate("gate SET 3", "SET island 3", 0.25)

    ########### Connect
    #above island
    Setup.add_junctionBIL("left of SET", "SET island above", "plus v/2 side lead", 1.0, 0.9)
    Setup.add_junctionBIL("right of SET", "SET island above", "minus v/2 side lead", 1.0, 0.9)

    #chain islands
    Setup.add_junctionBIL("chain junction 0", "SET island 0", "left chain lead", 0.01, 0.9)
    Setup.add_junctionBTI("chain junction 1", "SET island 0", "SET island 1", 0.01, 2.7)
    Setup.add_junctionBTI("chain junction 2", "SET island 1", "SET island 2", 0.01, 0.9)
    Setup.add_junctionBTI("chain junction 3", "SET island 2", "SET island 3", 0.01, 0.9)
    Setup.add_junctionBIL("chain junction 4", "SET island 3", "right chain lead", 0.01, 0.9)

    #### Connect island to chain
    if connection == 0:
        Setup.add_capacitanceBTI("capaticance between chain and above island", "SET island above", "SET island 0", 0.1)
    elif connection == 1:
        Setup.add_capacitanceBTI("capaticance between chain and above island", "SET island above", "SET island 1", 0.1)
    elif connection == 2:
        Setup.add_capacitanceBTI("capaticance between chain and above island", "SET island above", "SET island 2", 0.1)
    elif connection == 3:
        Setup.add_capacitanceBTI("capaticance between chain and above island", "SET island above", "SET island 3", 0.1)

    Setup.finish()
    return Setup

##### question a
# Setup = create_single_SET()

# Vbias = np.linspace(0, 1.0, 50, dtype=float)
# Vgate = np.linspace(0, 5000, 25, dtype=float)

# currents1 = []

# for bias_voltage in Vbias:
#     Setup.set_lead_voltage("plus v/2 side lead", bias_voltage / 2)
#     Setup.set_lead_voltage("minus v/2 side lead", -bias_voltage / 2)
#     currents1_at_this_bias_voltage = []
#     print("NEW BIAS VOLTAGE")
#     for gate_voltage in Vgate:
#         Setup.set_gate_voltage("gate lead of SET", gate_voltage)
#         current_lead1, current_lead2 = Setup.give_a_run(stop='charge', charge=["left of SET", 100])
#         currents1_at_this_bias_voltage.append(current_lead1)
#     currents1.append(currents1_at_this_bias_voltage)

# currents1_np = np.array(currents1)

# # Plot V-I curves for various gate voltages
# plt.figure()
# for i, gate_voltage in enumerate(Vgate):
#     plt.plot(Vbias, currents1_np[:, i], "o-", label=f"Gate Voltage = {gate_voltage}")
#     plt.xlabel("Bias Voltage (V)")
#     plt.ylabel("Current (A)")
#     # plt.title(f"V-I Curve at Gate Voltage = {gate_voltage}")
#     plt.grid(True)
#     plt.legend()

# plt.show()

# output = Setup.runit(1000,np.array([0,0]),np.array([0]),np.array([0.5,-0.5]),np.array([0.1]), charge=("0",100))
# print(type(output))
# print(type(output[0]))
# # print(output)
# print(len(output))
# print(len(output[0]))
# result = np.array(output)
# print(result.shape)

# plt.figure()
# plt.scatter(result[:,0], result[:,1])
# plt.show()
