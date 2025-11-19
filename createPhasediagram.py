from calcNucleationTemp import getNuclTemp

import numpy as np
import matplotlib.pyplot as plt

N = 10
# l3_range = np.linspace(0, 2, N)
# l4_range = np.linspace(1, 3, N)

l3_range = np.logspace(-1, 0, N)
l4_range = np.logspace(-4, -2, N)
Tnucl = np.zeros((N,N))


# A = 1
# T0 = 10

counter = 0
cmax = N*N
for i,l3 in enumerate(l3_range):
    for j, l4 in enumerate(l4_range):
        counter +=1
        print(f"Iteration {counter}/{cmax}")
        Tnucl[i,j] = getNuclTemp(l3, l4, 1000)



Tnucl[np.where(Tnucl == 0)] = np.nan
abc = plt.pcolor(l3_range, l4_range, Tnucl)
clb = plt.colorbar(abc)

plt.xscale("log")
plt.yscale("log")
clb.ax.set_ylabel(r"$T_{nucl}$")
plt.xlabel(r"$\lambda_3$")
plt.ylabel(r"$\lambda_4$")
plt.show()
