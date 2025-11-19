"""This modules provides the interface to BSMPT to calculate
the nucleation temperature of a cosmological first order phase transition."""
import ctypes
import pathlib

import numpy as np

# Import the library
libname = pathlib.Path().absolute() / "libBSMPTinterface.so"
c_lib = ctypes.CDLL(libname)
c_lib.getPercTempConformal.restype = ctypes.c_double

def getPercTempConformal(g, y, vev, Tmax=300, verbose=False):
    """Calculate the nucleation temperature of the phase transition.

    Parameters
    ----------


    Returns
    ----------
    Tnucl : float
        The nucleation temperature of the phase transition."""

    # Prepare the input for C++ function call
    _g = ctypes.c_double(g)
    _y = ctypes.c_double(y)
    _vev = ctypes.c_double(vev)
    _Tmax = ctypes.c_double(Tmax)

    # Call the function getNuclTemp from libBSMPTinterface.so
    Tperc = c_lib.getPercTempConformal(_g, _y, _vev, _Tmax)

    # Check for sensible output
    if np.isnan(Tperc) or Tperc == 0.0:
        if verbose:
            print("Could not calculate the nucleation temperature!")
            print("This could be because of a 2nd order transition" + \
                  "or no phase transition at all.")
            print("Returning 0.")
        return 0.0
    return Tperc



# Example input parameters for which we get a
# first order phase transition
if __name__=="__main__":
    g = 0.3
    y = 0.2
    vev = 1000
    Tperc = getPercTempConformal(g, y, vev, Tmax=300, verbose=True)
    print("Found a first order phase transition with a percolation temperature of Tperc = {:2.3f}".format(Tperc))
