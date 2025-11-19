import numpy as np
import matplotlib.pyplot as plt


data = np.loadtxt("out.dat", skiprows=1)
phi, _, Veff, _, _,  = data.T

plt.plot(phi, Veff, label="Veff")
# plt.plot(phi, Vtree, label="Vtree")
# plt.plot(phi, V1loop, label="V1loop")
# plt.plot(phi, Vct, label="Vct")
plt.legend()
plt.show()
