"""Rectangular microstrip patch: transmission-line / cavity-model design equations.

References
----------
C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., Wiley, 2016,
chapter 14 (eqs. 14-1, 14-2, 14-6, 14-7; inset feed 14-20a; Example 14.1).
D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley, 2012, sec. 3.8
(microstrip synthesis, eqs. 3.195-3.197).
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.integrate import quad
from scipy.special import j0, sici

C0 = 299_792_458.0


def eps_eff(er: float, h: float, w: float) -> float:
    """Effective permittivity, Balanis (14-1), valid for W/h > 1."""
    return (er + 1) / 2 + (er - 1) / 2 * (1 + 12 * h / w) ** -0.5


def width(f: float, er: float) -> float:
    """Patch width for efficient radiation, Balanis (14-6)."""
    return C0 / (2 * f) * np.sqrt(2 / (er + 1))


def delta_l(h: float, w: float, ee: float) -> float:
    """Fringing length extension, Hammerstad, Balanis (14-2)."""
    return 0.412 * h * (ee + 0.3) * (w / h + 0.264) / ((ee - 0.258) * (w / h + 0.8))


def length(f: float, er: float, h: float, w: float) -> float:
    """Physical patch length for TM010 resonance at f, Balanis (14-7)."""
    ee = eps_eff(er, h, w)
    return C0 / (2 * f * np.sqrt(ee)) - 2 * delta_l(h, w, ee)


def resonant_freq(l: float, w: float, er: float, h: float) -> float:
    ee = eps_eff(er, h, w)
    return C0 / (2 * (l + 2 * delta_l(h, w, ee)) * np.sqrt(ee))


def _g1(w: float, f: float) -> float:
    """Single-slot conductance, Balanis (14-17)/(14-18a), integrated numerically."""
    k0 = 2 * np.pi * f / C0
    x = k0 * w
    integrand = lambda th: (np.sin(x / 2 * np.cos(th)) / np.cos(th)) ** 2 * np.sin(th) ** 3
    i1, _ = quad(integrand, 0, np.pi, limit=200)
    return i1 / (120 * np.pi ** 2)


def _g12(w: float, l: float, f: float) -> float:
    """Mutual conductance between the two radiating slots, Balanis (14-18a)."""
    k0 = 2 * np.pi * f / C0
    integrand = lambda th: ((np.sin(k0 * w / 2 * np.cos(th)) / np.cos(th)) ** 2
                            * j0(k0 * l * np.sin(th)) * np.sin(th) ** 3)
    v, _ = quad(integrand, 0, np.pi, limit=400)
    return v / (120 * np.pi ** 2)


def edge_resistance(w: float, l: float, f: float) -> float:
    """Input resistance at the radiating edge, Balanis (14-17): 1 / (2 (G1 + G12))."""
    return 1 / (2 * (_g1(w, f) + _g12(w, l, f)))


def inset_depth(r_edge: float, l: float, z0: float = 50.0) -> float:
    """Inset y0 so that R(y0) = R_edge cos^2(pi y0 / L) = z0, Balanis (14-20a)."""
    return l / np.pi * np.arccos(np.sqrt(z0 / r_edge))


def microstrip_width(z0: float, er: float, h: float) -> float:
    """Line width for impedance z0, Pozar (3.197)."""
    a = z0 / 60 * np.sqrt((er + 1) / 2) + (er - 1) / (er + 1) * (0.23 + 0.11 / er)
    b = 377 * np.pi / (2 * z0 * np.sqrt(er))
    wh = 8 * np.exp(a) / (np.exp(2 * a) - 2)
    if wh > 2:
        wh = 2 / np.pi * (b - 1 - np.log(2 * b - 1) + (er - 1) / (2 * er) * (np.log(b - 1) + 0.39 - 0.61 / er))
    return wh * h


def microstrip_z0(w: float, er: float, h: float) -> float:
    """Characteristic impedance, Pozar (3.195)-(3.196)."""
    ee = (er + 1) / 2 + (er - 1) / 2 / np.sqrt(1 + 12 * h / w)
    u = w / h
    if u <= 1:
        return 60 / np.sqrt(ee) * np.log(8 / u + u / 4)
    return 120 * np.pi / (np.sqrt(ee) * (u + 1.393 + 0.667 * np.log(u + 1.444)))


@dataclass
class PatchDesign:
    f: float
    er: float
    h: float
    W: float
    L: float
    eps_eff: float
    dL: float
    R_edge: float
    y0: float
    W_feed: float
    f_check: float

    def table(self) -> str:
        mm = 1e3
        rows = [("frequency", f"{self.f/1e9:.3f} GHz"), ("substrate er / h", f"{self.er} / {self.h*mm:.3f} mm"),
                ("patch width W", f"{self.W*mm:.3f} mm"), ("patch length L", f"{self.L*mm:.3f} mm"),
                ("eps_eff", f"{self.eps_eff:.4f}"), ("fringing dL", f"{self.dL*mm:.4f} mm"),
                ("edge resistance", f"{self.R_edge:.1f} ohm"), ("inset depth y0 (50 ohm)", f"{self.y0*mm:.3f} mm"),
                ("50 ohm line width", f"{self.W_feed*mm:.3f} mm"), ("resonance check", f"{self.f_check/1e9:.4f} GHz")]
        return "\n".join(f"{k:<26}{v}" for k, v in rows)


def design(f: float = 28e9, er: float = 2.2, h: float = 0.254e-3, z0: float = 50.0) -> PatchDesign:
    w = width(f, er)
    l = length(f, er, h, w)
    ee = eps_eff(er, h, w)
    r = edge_resistance(w, l, f)
    return PatchDesign(f, er, h, w, l, ee, delta_l(h, w, ee), r, inset_depth(r, l, z0),
                       microstrip_width(z0, er, h), resonant_freq(l, w, er, h))


if __name__ == "__main__":
    print(design().table())
