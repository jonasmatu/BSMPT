import ctypes
import pathlib

import numpy as np
import matplotlib.pyplot as plt

# Import the library
libname = pathlib.Path().absolute() / "libBSMPTinterface.so"
c_lib = ctypes.CDLL(libname)
c_lib.test2HDM.restype = ctypes.c_double
c_lib.get2HDM_potential.restype = ctypes.c_double


def test2HDM(type, L1, L2, L3, L4, RL5, RealMMix, TanBeta):
    """Calculate the nucleation temperature of the phase transition.

    Parameters
    ----------


    Returns
    ----------
    Tnucl : float
        The nucleation temperature of the phase transition."""

    # Prepare the input for C++ function call
    _type = ctypes.c_double(type)
    _L1 = ctypes.c_double(L1)
    _L2 = ctypes.c_double(L2)
    _L3 = ctypes.c_double(L3)
    _L4 = ctypes.c_double(L4)
    _RL5 = ctypes.c_double(RL5)
    _RealMMix = ctypes.c_double(RealMMix)
    _TanBeta = ctypes.c_double(TanBeta)
    _Tmax =  ctypes.c_double(300)
    

    # Call the function getNuclTemp from libBSMPTinterface.so
    Tnucl = c_lib.test2HDM(_type, _L1, _L2, _L3, _L4, _RL5, _RealMMix, _TanBeta)

    # Check for sensible output
    if np.isnan(Tnucl) or Tnucl == 0.0:
        print("Could not calculate the nucleation temperature!")
        print("This could be because of a 2nd order transition \
        or no phase transition at all.")
        print("Returning 0.")
        return 0.0
    return Tnucl


def print2HDM(type, L1, L2, L3, L4, RL5, RealMMix, TanBeta):
    """Calculate the nucleation temperature of the phase transition.

    Parameters
    ----------


    Returns
    ----------
    Tnucl : float
        The nucleation temperature of the phase transition."""

    # Prepare the input for C++ function call
    _type = ctypes.c_double(type)
    _L1 = ctypes.c_double(L1)
    _L2 = ctypes.c_double(L2)
    _L3 = ctypes.c_double(L3)
    _L4 = ctypes.c_double(L4)
    _RL5 = ctypes.c_double(RL5)
    _RealMMix = ctypes.c_double(RealMMix)
    _TanBeta = ctypes.c_double(TanBeta)
    _T =  ctypes.c_double(1000)

    # Call the function getNuclTemp from libBSMPTinterface.so
    c_lib.get2HDM_potential(_type, _L1, _L2, _L3, _L4, _RL5, _RealMMix, _TanBeta, _T)

    xx, Vtree, VT, Vdaisy, Vct, Vtot = np.loadtxt("potential_R2HDM.txt", skiprows=1).T

    plt.plot(xx, Vtree, label="Vtree")
    plt.plot(xx, VT, label="VT")
    plt.plot(xx, Vdaisy, label="Vdaisy")
    plt.plot(xx, Vct, label="Vct")
    plt.plot(xx, Vtot, label="Vtot")
    plt.legend()
    plt.show()
    
    

    # # Check for sensible output
    # if np.isnan(Tnucl) or Tnucl == 0.0:
    #     print("Could not calculate the nucleation temperature!")
    #     print("This could be because of a 2nd order transition \
    #     or no phase transition at all.")
    #     print("Returning 0.")
    #     return 0.0
    # return Tnucl


# Example input parameters for which we get a
# first order phase transition

# bp0
type = 1
L1 = 1.11405570988731
L2 = 0.265462785619626
L3 = 6.44497162857356
L4 = -2.91830275471595
RL5 = -2.18822293168876
RealMMix = 2845.61671339369
TanBeta = 12.8162330036524

# BP1
# type = 1
# L1 = 6.931
# L2 = 0.2631
# L3 = 1.287
# L4 = 4.772
# RL5 = 4.728
# RealMMix = 1.893e4
# TanBeta = 16.578

# Tnucl = test2HDM(type, L1, L2, L3, L4, RL5, RealMMix, TanBeta)
print2HDM(type, L1, L2, L3, L4, RL5, RealMMix, TanBeta)
# print("Found a first order phase transition with a nucleation temperature of Tnucl = {:2.3f}".format(Tnucl))

