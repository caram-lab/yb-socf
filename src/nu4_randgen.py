# Originated by BYL 2021 - 2023, converted by BYL from MATLAB to Python.
import sys
sys.dont_write_bytecode = True
import argparse
import numpy as np
from scipy.io import savemat
from decimal import Decimal as decimal
from socf import data, read_input


def geometries(xyz, q):
    r = np.loadtxt(data / 'nu4_snapshots.txt')
    if r.shape != (28, 3) or not np.isfinite(r).all():
        raise ValueError('expected four finite 7-atom snapshots')
    m2, m1, p1, p2 = r.reshape(4, 7, 3)
    gs = np.column_stack((xyz, q))

    # yb-relative coordinates; transfer snapshot offsets without rotation
    m2, m1, p1, p2 = [r[1:] - r[0] for r in (m2, m1, p1, p2)]
    ref = (m2 + p2)/2
    m2, m1, p1, p2 = [gs[:, :3] + (r - ref) for r in (m2, m1, p1, p2)]
    r = np.array([m2, m1, gs[:, :3], p1, p2])
    return r, gs[:, 3].copy()


def widths(a, r):
    l = np.ptp(r, axis=0)
    return a*l/np.linalg.norm(l[0])


def run():
    p = argparse.ArgumentParser()
    p.add_argument('a', type=float)
    a = p.parse_args().a
    if not np.isfinite(a) or a <= 0:
        p.error('a must be finite and positive')
    labels, xyz, q = read_input(data / 'xyzq.inp')
    if labels != ['o3', 'cl1', 'o1', 'o2', 's1', 's2']:
        p.error('unexpected atom order in xyzq.inp')
    r, q = geometries(xyz, q)
    l = widths(a, r)
    n = 200
    seed = 2026
    rng = np.random.default_rng(seed)
    sampler = r[2, :, :, None] + (rng.normal(size=(6, 3, n))-0.5)*l[:, :, None]
    whole, _, frac = format(decimal(str(a)), 'f').partition('.')
    suffix = whole + frac.ljust(2, '0')
    file = f'nu4_{n:g}_{suffix}.mat'
    savemat(file, {'sampler': sampler})
    print('a (angstrom):', a, 'n:', n, 'seed:', seed)
    print('coordinate standard deviations (angstrom):')
    print(l)
    print('output:', file)


if __name__ == '__main__':
    run()
