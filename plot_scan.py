import h5py
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

import argparse


def plotTperc(hfile):
    f = h5py.File(hfile, 'r')
    g = f["Scan"]
    n = g.attrs['npoints']
    grange = np.logspace(np.log10(g.attrs['gstart']), np.log10(g.attrs['gstop']), n)
    try:
        yrange = np.logspace(np.log10(g.attrs['ystart']), np.log10(g.attrs['ystop']), n)
    except:
        yrange = np.logspace(np.log10(g.attrs['lstart']), np.log10(g.attrs['lstop']), n)

    data = f["Data"]
    Tperc = data["Tperc"][:,:]

    Tperc[np.where(Tperc == 0)] = np.nan

    vmin = np.nanmin(Tperc)
    vmax = np.nanmax(Tperc)
    norm = mpl.colors.Normalize(vmin=vmin, vmax=vmax)

    fig, ax = plt.subplots(1,1)
    abc = ax.pcolor(yrange, grange, Tperc, norm=norm, cmap="viridis")
    clb = plt.colorbar(abc, norm=norm)
    clb.ax.set_ylabel(r"$T_{\mathrm{perc}}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("y")
    ax.set_ylabel("g")

    plt.show()


if __name__=="__main__":
    parser = argparse.ArgumentParser("Parameter scan for Tperc of conformal model.")
    parser.add_argument('-f', '--file', type=str)

    args = parser.parse_args()

    if args.file != None:
        plotTperc(args.file)
