"""2-D electrostatic check of a microstrip line, independent of any closed-form fit.

Solves div(eps grad V) = 0 by finite differences in a grounded box, with the strip (zero thickness) at 1 V.
C = eps0 * integral eps |grad V|^2, and the line follows from the capacitance with (C) and without (C0) the
dielectric: eps_eff = C / C0, Z0 = 1 / (c sqrt(C C0)).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

EPS0 = 8.8541878128e-12
C0 = 299_792_458.0


def capacitance(er: float, h: float, w: float, d: float, box_w: float = 16.0, box_h: float = 10.0) -> float:
    """Capacitance per metre of a strip of width w on a substrate of height h (lengths in mm, grid step d)."""
    nx = int(round(box_w / d)) + 1
    nz = int(round(box_h / d)) + 1
    x = np.linspace(-box_w / 2, box_w / 2, nx)
    ih = int(round(h / d))
    eps = np.ones((nx - 1, nz - 1))
    eps[:, :ih] = er

    fixed = np.zeros((nx, nz), bool)
    val = np.zeros((nx, nz))
    fixed[[0, -1], :] = True
    fixed[:, [0, -1]] = True
    strip = np.abs(x) <= w / 2 + 1e-9
    fixed[strip, ih] = True
    val[strip, ih] = 1.0

    # link permittivities (mean of the two cells next to each link), padded at the box edges
    ep = np.pad(eps, 1, mode="edge")
    e_xp = (ep[1:, :-1] + ep[1:, 1:]) / 2      # link (i, k) -> (i+1, k), shape (nx, nz)
    e_zp = (ep[:-1, 1:] + ep[1:, 1:]) / 2      # link (i, k) -> (i, k+1)
    e_xm = np.roll(e_xp, 1, axis=0)
    e_zm = np.roll(e_zp, 1, axis=1)

    idx = np.arange(nx * nz).reshape(nx, nz)
    free = ~fixed
    rows, cols, data = [], [], []
    rows.append(idx[fixed]); cols.append(idx[fixed]); data.append(np.ones(fixed.sum()))
    ii, kk = np.nonzero(free)
    p = idx[ii, kk]
    rows.append(p); cols.append(p)
    data.append(e_xp[ii, kk] + e_xm[ii, kk] + e_zp[ii, kk] + e_zm[ii, kk])
    for di, dk, e in ((1, 0, e_xp), (-1, 0, e_xm), (0, 1, e_zp), (0, -1, e_zm)):
        rows.append(p); cols.append(idx[ii + di, kk + dk]); data.append(-e[ii, kk])
    a = sp.csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))), shape=(nx * nz,) * 2)
    v = spl.spsolve(a, val.ravel()).reshape(nx, nz)

    ex = np.diff(v, axis=0) / d
    ez = np.diff(v, axis=1) / d
    w2 = 0.5 * (ex[:, :-1] ** 2 + ex[:, 1:] ** 2) + 0.5 * (ez[:-1, :] ** 2 + ez[1:, :] ** 2)
    return EPS0 * float(np.sum(eps * w2)) * d * d


def line(er: float, h: float, w: float, d: float) -> tuple[float, float]:
    """(eps_eff, Z0 in ohm) of the microstrip from the 2-D solve."""
    c = capacitance(er, h, w, d)
    c0 = capacitance(1.0, h, w, d)
    return c / c0, 1 / (C0 * np.sqrt(c * c0))


if __name__ == "__main__":
    for d in (0.127, 0.0635, 0.03175):
        e, z = line(3.66, 0.508, 1.1, d)
        print(f"grid {d:.5f} mm: eps_eff {e:.4f}, Z0 {z:.2f} ohm")
