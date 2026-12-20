# Originated by BYL 2021 - 2023, converted by BYL from MATLAB to Python.
import sys
sys.dont_write_bytecode = True
import argparse
import numpy as np
from socf import read_input, data, rot, coefficients
from socf import method, levels, transitions, print_gaps


def run():
    p = argparse.ArgumentParser()
    p.add_argument('axis', choices=['x', 'y', 'z'])
    p.add_argument('angle', type=float)
    a = p.parse_args()
    atom = 'o3'
    displacement = 0.19
    labels, xyz, charge = read_input(data / 'xyzq.inp')
    if atom not in labels:
        p.error('unknown atom')
    if not np.isfinite(a.angle):
        p.error('angle must be finite')

    method()
    i = labels.index(atom)
    j = 'xyz'.index(a.axis)
    xm = xyz.copy()
    xp = xyz.copy()
    xm[i, j] -= displacement
    xp[i, j] += displacement
    xr = rot.from_euler(a.axis, a.angle, degrees=True).apply(xyz)

    cases = [('equilibrium', xyz), ('displacement_minus', xm),
             ('displacement_plus', xp), ('rotation', xr)]
    print('axis:', a.axis, 'angle (deg):', a.angle)
    print('mobile atom:', atom, 'displacement (a):', displacement)
    e0 = levels(coefficients(xyz, charge))

    for case, x in cases:
        print('\n' + case)
        print('atom x y z charge')
        for atom, r, q in zip(labels, x, charge):
            print(f'{atom:4s}', *[f'{v:14.8f}' for v in r], q)
        b = coefficients(x, charge)
        e = levels(b)
        print('levels (ev):', *[f'{v:.8f}' for v in e])
        print_gaps('a1, a2, a3 (ev):', transitions(e))
        print_gaps('gap change (mev):',
                   1000*(transitions(e)-transitions(e0)))
        if case == 'rotation':
            err = np.max(abs(e-e0))
            print('max level change (ev):', f'{err:.8g}')


if __name__ == '__main__':
    run()
