# Originated by BYL 2021 - 2023, converted by BYL from MATLAB to Python.
import csv
import numpy as np
from math import factorial
from pathlib import Path as path
from functools import lru_cache
from scipy.spatial.transform import Rotation as rot
from sympy.physics.wigner import wigner_3j

def spherical(k, q, theta, phi):
    m = abs(q)
    x = np.cos(theta)
    p = np.ones_like(x)
    for j in range(1, m + 1):
        p = -(2*j - 1)*np.sin(theta)*p
    if k > m:
        p0 = p
        p = (2*m + 1)*x*p0
        for j in range(m + 2, k + 1):
            p1 = ((2*j - 1)*x*p - (j + m - 1)*p0)/(j - m)
            p0, p = p, p1
    c = np.sqrt((2*k + 1)*factorial(k - m)/
                (4*np.pi*factorial(k + m)))
    y = c*p*np.exp(1j*m*phi)
    if q < 0:
        y = (-1)**m*np.conj(y)
    return y


root = path(__file__).resolve().parent.parent
data = root / 'data'
cm = 8065.54429
ranks = (2, 4, 6)
xi = -2887.0


def read_input(file):
    with open(file) as f:
        data = [line.split() for line in f if line.strip()]
    if not data or any(len(r) != 5 for r in data):
        raise ValueError('expected atom x y z charge')
    labels = [r[0].lower() for r in data]
    values = np.array([r[1:] for r in data], float)
    if len(set(labels)) != len(labels):
        raise ValueError('atom labels must be unique')
    if not np.all(np.isfinite(values)):
        raise ValueError('nonfinite input')
    return labels, values[:, :3], values[:, 3]


m = np.arange(3, -4, -1)
lz = np.diag(m)
lp = np.diag(np.sqrt(12 - m[1:] * (m[1:] + 1)), 1)
ls = np.block([[lz / 2, lp.T / 2], [lp / 2, -lz / 2]])


@lru_cache(None)
def tensor(k, q):
    t = np.zeros((7, 7))
    w = 7 * float(wigner_3j(3, k, 3, 0, 0, 0))
    for i, a in enumerate(range(3, -4, -1)):
        for j, b in enumerate(range(3, -4, -1)):
            t[i, j] = (-1.0)**a * w * float(
                wigner_3j(3, k, 3, -a, q, b))
    return t


def radial(k):
    return (895.69688**2 * factorial(8 + k) /
            14.715**(9 + k) * 0.52917721067**k)


def coefficients(positions, charges):
    x = np.asarray(positions, float)
    z = np.asarray(charges, float)
    r = np.linalg.norm(x, axis=1)
    if np.any(r <= 0) or not np.all(np.isfinite(x)):
        raise ValueError('invalid ligand positions')
    theta = np.arccos(np.clip(x[:, 2] / r, -1, 1))
    phi = np.arctan2(x[:, 1], x[:, 0])
    b = {}
    for k in ranks:
        c = 14.399645478 * cm * radial(k)
        w = z / r**(k + 1) * np.sqrt(4 * np.pi / (2*k + 1))
        b[k] = np.array([c * np.sum(w * np.conj(
            spherical(k, q, theta, phi))) for q in range(k + 1)])
    return b


def method():
    print('method: non-hermitian paired tensor; real eigenvalue parts')


def hamiltonian(b):
    h = np.zeros((7, 7), complex)
    for k, bs in b.items():
        h += bs[0] * tensor(k, 0)
        for q in range(1, k + 1):
            h += bs[q] * (tensor(k, q) + tensor(k, -q))
    return xi * ls + np.kron(np.eye(2), h)


def levels(b):
    h = hamiltonian(b)
    e = np.sort(np.linalg.eigvals(h).real)
    if np.max(abs(e[::2] - e[1::2])) > 1e-6:
        raise ValueError('eigenvalues not paired')
    return e.reshape(7, 2).mean(axis=1) / cm


def transitions(e):
    e = np.asarray(e)
    return e[..., 4:] - e[..., 0, None]


def stats(e):
    g = e[:, 0]
    ex = e[:, 4:]
    gap = transitions(e)
    sigma = gap.std(axis=0) * 1000
    return (gap.mean(axis=0), sigma,
            2*np.sqrt(2*np.log(2))*sigma,
            np.cov(g, ex.T)[0, 1:] / np.var(g, ddof=1),
            np.corrcoef(g, ex.T)[0, 1:])


def write_csv(name, header, rows):
    with path(name).open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def print_gaps(name, a):
    print(f'{name:30s}', ' '.join(f'{v:11.6f}' for v in a))
