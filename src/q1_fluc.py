# Originated by BYL 2021 - 2023, converted by BYL from MATLAB to Python.
import sys
sys.dont_write_bytecode = True
import argparse
import numpy as np
from socf import read_input, data, coefficients
from socf import method, levels, transitions, stats, write_csv


def run():
    p = argparse.ArgumentParser()
    p.add_argument('atom')
    p.add_argument('length', type=float)
    a = p.parse_args()
    n = 400
    seed = 2026
    labels, xyz, charge = read_input(data / 'xyzq.inp')
    if a.atom not in labels:
        p.error('unknown atom')
    if not np.isfinite(a.length) or a.length <= 0:
        p.error('box length must be finite and positive')

    method()
    i = labels.index(a.atom)
    rng = np.random.default_rng(seed)
    u = rng.uniform(-0.5, 0.5, (n, 3))
    e = np.zeros((n, 7))
    pos = np.zeros((n, 3))

    for j in range(n):
        x = xyz.copy()
        x[i] += a.length*u[j]
        pos[j] = x[i]
        e[j] = levels(coefficients(x, charge))

    gap = transitions(e)
    mean, sigma, width, slope, corr = stats(e)
    print('atom:', a.atom, 'box length (a):', a.length)
    print('n:', n, 'seed:', seed)
    print('\nband      mean (ev)   fwhm (mev)       slope           r')
    for j in range(3):
        print(f'a{j+1}    {mean[j]:12.6f} {width[j]:12.4f}'
              f' {slope[j]:12.5f} {corr[j]:12.5f}')

    header = ['sample', *[f'e{k}_{k+1}_ev' for k in range(1,14,2)],
              'a1_ev', 'a2_ev', 'a3_ev', 'x_a', 'y_a', 'z_a']
    rows = [[j+1, *e[j], *gap[j], *pos[j]] for j in range(n)]
    file = f'q1_{a.atom}_{a.length:g}.csv'
    write_csv(file, header, rows)
    print('\noutput:', file)


if __name__ == '__main__':
    run()
