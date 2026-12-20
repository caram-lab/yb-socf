# Originated by BYL 2021 - 2023, converted by BYL from MATLAB to Python.
import sys
sys.dont_write_bytecode = True
import argparse
from socf import read_input, ranks, coefficients
from socf import levels, method


def run():
    p = argparse.ArgumentParser()
    p.add_argument('file')
    a = p.parse_args()

    labels, xyz, charge = read_input(a.file)
    method()

    print('\natom x y z charge')
    for atom, x, q in zip(labels, xyz, charge):
        print(atom, *x, q)

    b = coefficients(xyz, charge)
    e = levels(b)

    print('\nk q real (cm^-1) imag (cm^-1)')
    for k in ranks:
        for q, v in enumerate(b[k]):
            print(f'{k:2d} {q:2d} {v.real:14.6f} {v.imag:14.6f}')

    print('\nstate       energy (ev)    relative (ev)')
    for i, v in enumerate(e):
        print(f'{2*i+1:2d},{2*i+2:<2d} {v:15.8f} {v-e[0]:15.8f}')

    print('\ninitial    final      gap (ev)')
    for i in range(4):
        for j in range(4, 7):
            gap = e[j] - e[i]
            print(f'{2*i+1:2d},{2*i+2:<2d}      '
                  f'{2*j+1:2d},{2*j+2:<2d}     {gap:12.8f}')


if __name__ == '__main__':
    run()
