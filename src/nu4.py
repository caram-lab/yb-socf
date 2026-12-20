# Originated by BYL 2021 - 2023, converted by BYL from MATLAB to Python.
import sys
sys.dont_write_bytecode = True
import argparse
import numpy as np
from scipy.io import loadmat
from socf import data, path, read_input, coefficients, levels, transitions, method, write_csv


def run():
    p = argparse.ArgumentParser()
    p.add_argument('file')
    a = p.parse_args()
    file = path(a.file)
    labels, xyz, q = read_input(data / 'xyzq.inp')
    if labels != ['o3', 'cl1', 'o1', 'o2', 's1', 's2']:
        p.error('unexpected atom order in xyzq.inp')
    sampler = loadmat(file)['sampler']
    if sampler.ndim != 3 or sampler.shape[:2] != (6, 3) or sampler.shape[2] < 2 or not np.isfinite(sampler).all():
        p.error('expected finite sampler with shape (6,3,n), n >= 2')
    pos = sampler.transpose(2, 0, 1)
    e = np.array([levels(coefficients(x, q)) for x in pos])
    gap = transitions(e)
    g = e[:, 0]
    ex = e[:, 4:]
    w = 2*np.sqrt(2*np.log(2))*gap.std(axis=0, ddof=1)*1000
    sl = np.cov(g, ex.T)[0, 1:]/np.var(g, ddof=1)
    r = np.corrcoef(g, ex.T)[0, 1:]
    method()
    print('charge source: xyzq.inp')
    print('input:', file, 'n:', len(e))
    print('band      mean (ev)   fwhm (mev)       slope           r')
    for j in range(3):
        print(f'a{j+1}    {gap[:,j].mean():12.6f} {w[j]:12.4f} {sl[j]:12.5f} {r[j]:12.5f}')
    header = ['sample', *[f'e{k}_{k+1}_ev' for k in range(1,14,2)],
              'a1_ev', 'a2_ev', 'a3_ev', *[f'{a}_{j}_a' for a in labels for j in 'xyz']]
    rows = [[j+1, *e[j], *gap[j], *pos[j].ravel()] for j in range(len(e))]
    out = file.stem + '.csv'
    write_csv(out, header, rows)
    print('output:', out)


if __name__ == '__main__':
    run()
