import numpy as np
import multiprocessing

import os
import h5py
import argparse


from calcPercTemp import getPercTempConformal



def init_datafile(hfile, n, grange, yrange, vev):
    with h5py.File(hfile, "w") as f:
        g = f.create_group('Scan')
        g.attrs['npoints'] = n
        g.attrs['v'] = vev
        g.attrs['gstart'], g.attrs['gstop'] = grange[0], grange[-1]
        g.attrs['ystart'], g.attrs['ystop'] = yrange[0], yrange[-1]

        m = f.create_group("Data")
        dTperc = m.create_dataset(name="Tperc", shape=(n,n))
        dg = m.create_dataset(name="g", shape=(n,n))
        dy = m.create_dataset(name="y", shape=(n,n))



def get_result(i, j, g, y, vev, Tmax):
    Tperc = getPercTempConformal(g, y, vev, Tmax)
    return i, j, g, y, vev, Tperc

def scan_params(n_jobs, n_grid, folder):
    vev = 1000
    grange = np.logspace(np.log10(0.3), np.log10(2), n_grid)
    yrange = np.logspace(-2, np.log10(2), n_grid)

    dfile = folder + "data.hdf5"

    init_datafile(dfile, n_grid, grange, yrange, vev)

    pool = multiprocessing.Pool(processes=n_jobs)

    model_params = []
    for i in range(len(grange)):
        for j in range(len(yrange)):
            params = (i, j, grange[i], yrange[j], vev, 3*vev)
            model_params.append(params)
    results = pool.starmap(get_result, model_params)

    for i in range(n_grid):
        for j in range(n_grid):
            datapoint = results[i*n_grid + j]
            save_datapoint(dfile, datapoint)
    
    pool.close()
    


    
def save_datapoint(hfile, datapoint):
    i, j, g, y, vev, Tperc = datapoint

    with h5py.File(hfile, 'a') as f:
        d = f["Data"]
        d["g"][i, j] = g
        d["y"][i, j] = y
        d["Tperc"][i, j] = Tperc

if __name__=="__main__":
    parser = argparse.ArgumentParser("Parameter scan for Tperc of conformal model.")
    parser.add_argument('-j', '--jobs', type=int)
    parser.add_argument('-n', '--gridsize', type=int)
    parser.add_argument('-f', '--folder', type=str)
    parser.add_argument('-v', '--verbose', type=str)

    args = parser.parse_args()

    folder = args.folder
    if folder[-1] != "/":
        folder += "/"
    if not os.path.exists(folder):
        os.makedirs(folder)
    scan_params(n_jobs=args.jobs, n_grid=args.gridsize,
                folder=folder)
            


