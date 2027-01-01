"""Shared pieces of the fits."""
import pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT), str(ROOT / 'check'), str(ROOT / 'fit')]
BUILD = ROOT / 'build'; BUILD.mkdir(exist_ok=True)
from korean_lunar_far import BERGER
A, R, PH = map(np.array, zip(*BERGER))
w = np.radians
wrap = lambda a: (a + 180) % 360 - 180


def hk(T):
    """e*sin and e*cos of the perihelion, Berger (1978); T = centuries after 2000"""
    a = np.radians(np.multiply.outer(np.asarray(T, float) + .5, R) + PH)
    return np.sin(a) @ A, np.cos(a) @ A


GRID = np.linspace(-2000, 2000, 400001)
_e2 = sum(x ** 2 for x in hk(GRID)); _i = np.concatenate([[0], np.cumsum((_e2[1:] + _e2[:-1]) / 2 * (GRID[1] - GRID[0]))])
_i = _i - np.interp(0, GRID, _i) - np.interp(0, GRID, _e2) * GRID
integral = lambda T: np.interp(T, GRID, _i) * 1e3       # integral of e^2 - e0^2


def precession(T):
    q = np.load(BUILD / 'precession.npz'); rate, co = q['rate'], q['co']
    x = T / 100; g = np.exp(-(T / 300) ** 2)
    o = co[0] + co[1] * T / 1000 + sum(co[i] * g * x ** i for i in range(2, 8))
    for i, m in enumerate(rate): o = o + co[8 + 2 * i] * np.sin(w(m * T)) + co[9 + 2 * i] * np.cos(w(m * T))
    return o


def solve(B, r):
    G = B.T @ B; G[np.diag_indices_from(G)] *= 1 + 1e-12
    return np.linalg.solve(G, B.T @ r)
