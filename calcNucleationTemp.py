"""This modules provides the interface to BSMPT to calculate
the nucleation temperature of a cosmological first order phase transition."""
import ctypes
import pathlib

import numpy as np

# Import the library
libname = pathlib.Path().absolute() / "libBSMPTinterface.so"
c_lib = ctypes.CDLL(libname)
c_lib.getNuclTempParametrisedPot.restype = ctypes.c_double
c_lib.getNuclTempFullPot.restype = ctypes.c_double
c_lib.getGstar2HDM.restype = ctypes.c_double
c_lib.testing2HDM.restype = ctypes.c_double

def getGstar2HDM(l1, l2, l3, l4, l5, m12, tanh_beta, type):
    _l1 = ctypes.c_double(l1)
    _l2 = ctypes.c_double(l2)
    _l3 = ctypes.c_double(l3)
    _l4 = ctypes.c_double(l4)
    _l5 = ctypes.c_double(l5)
    _m12 = ctypes.c_double(m12)
    _tanh_beta = ctypes.c_double(tanh_beta)
    _type = ctypes.c_double(type)

    gstar = c_lib.getGstar2HDM(_l1, _l2, _l3, _l4, _l5, _m12, _tanh_beta, _type)
    return gstar


def test2HDM(l1=0.28894, l2=0.26237, l3=5.80958300958301, l4=-2.17494, l5=-2.24170, m12=1573.171, tanh_beta=21.3949, type=1):
    _l1 = ctypes.c_double(l1)
    _l2 = ctypes.c_double(l2)
    _l3 = ctypes.c_double(l3)
    _l4 = ctypes.c_double(l4)
    _l5 = ctypes.c_double(l5)
    _m12 = ctypes.c_double(m12)
    _tanh_beta = ctypes.c_double(tanh_beta)
    _type = ctypes.c_double(type)

    res = c_lib.testing2HDM(_l1, _l2, _l3, _l4, _l5, _m12, _tanh_beta, _type)
    return res


def getNuclTempParametrisedPot(D, A, lam, T0, Tmax=300, verbose=False):
    """Calculate the nucleation temperature of the phase transition.

    Parameters
    ----------


    Returns
    ----------
    Tnucl : float
        The nucleation temperature of the phase transition."""

    # Prepare the input for C++ function call
    _D = ctypes.c_double(D)
    _A = ctypes.c_double(A)
    _l = ctypes.c_double(lam)
    _T0 = ctypes.c_double(T0)
    _Tmax = ctypes.c_double(Tmax)

    # Call the function getNuclTemp from libBSMPTinterface.so
    Tnucl = c_lib.getNuclTempParametrisedPot(_D, _A, _l, _T0, _Tmax)

    # Check for sensible output
    if np.isnan(Tnucl) or Tnucl == 0.0:
        if verbose:
            print("Could not calculate the nucleation temperature!")
            print("This could be because of a 2nd order transition" + \
                  "or no phase transition at all.")
            print("Returning 0.")
        return 0.0
    return Tnucl


def getNuclTempFullPot(g, lam, vev, Tmax=300, verbose=False):
    """Calculate the nucleation temperature of the phase transition.

    Parameters
    ----------


    Returns
    ----------
    Tnucl : float
        The nucleation temperature of the phase transition."""

    # Prepare the input for C++ function call
    _g = ctypes.c_double(g)
    _lam = ctypes.c_double(lam)
    _vev = ctypes.c_double(vev)
    _Tmax = ctypes.c_double(Tmax)

    # Call the function getNuclTemp from libBSMPTinterface.so
    Tnucl = c_lib.getNuclTempFullPot(_g, _lam, _vev, _Tmax)

    # Check for sensible output
    if np.isnan(Tnucl) or Tnucl == 0.0:
        if verbose:
            print("Could not calculate the nucleation temperature!")
            print("This could be because of a 2nd order transition" + \
                  "or no phase transition at all.")
            print("Returning 0.")
        return 0.0
    return Tnucl



# Example input parameters for which we get a
# first order phase transition
if __name__=="__main__":
    D = 1
    A = 1.5
    lam = 2
    T0 = 10
    A=1.6631578947368424
    lam=0.1
    A=2.7052631578947373
    lam=10.0

    Tnucl = getNuclTempParametrisedPot(D, A, lam, T0, Tmax=300, verbose=True)
    print("Found a first order phase transition with a nucleation temperature of Tnucl = {:2.3f}".format(Tnucl))

    g = 0.2
    l = 4e-4
    vev = 1000
    Tnucl = getNuclTempFullPot(g, l, vev, Tmax=300, verbose=True)
    print("Found a first order phase transition with a nucleation temperature of Tnucl = {:2.3f}".format(Tnucl))
