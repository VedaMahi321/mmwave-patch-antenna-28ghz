"""Closed-form references for the periodic-stub microstrip tile.

Microstrip: Hammerstad and Jensen, "Accurate models for microstrip computer-aided design",
IEEE MTT-S Digest 1980 (static eps_eff and Z0); Kirschning and Jansen, Electronics Letters 18(6), 1982
(dispersion of eps_eff).

Beam direction of a periodically loaded line: the n-th space harmonic has
beta_n = beta + 2 pi n / p and radiates at sin(theta_n) = beta_n / k0 when |beta_n| < k0 (Oliner and Jackson,
"Leaky-wave antennas", ch. 11 in Volakis, Antenna Engineering Handbook, 4th ed.). Theta is measured from
broadside (+z) towards the direction of travel (+x).
"""
from __future__ import annotations

import numpy as np

C0 = 299_792_458.0

# tile parameters (mm), as in the original model
ER, H, W = 3.66, 0.508, 1.1
PERIOD = 5.0          # stubs alternate sides every 2.5 mm, so the geometry repeats every 5 mm
SUB_PERIOD = 2.5


def eps_eff_static(er: float, h: float, w: float) -> float:
    u = w / h
    a = 1 + np.log((u**4 + (u / 52) ** 2) / (u**4 + 0.432)) / 49 + np.log(1 + (u / 18.1) ** 3) / 18.7
    b = 0.564 * ((er - 0.9) / (er + 3)) ** 0.053
    return (er + 1) / 2 + (er - 1) / 2 * (1 + 10 / u) ** (-a * b)


def z0_static(er: float, h: float, w: float) -> float:
    u = w / h
    f = 6 + (2 * np.pi - 6) * np.exp(-((30.666 / u) ** 0.7528))
    z01 = 60 * np.log(f / u + np.sqrt(1 + (2 / u) ** 2))
    return z01 / np.sqrt(eps_eff_static(er, h, w))


def eps_eff(f_hz, er: float = ER, h_mm: float = H, w_mm: float = W):
    """Kirschning-Jansen dispersive eps_eff (valid to f*h = 25 GHz mm)."""
    u = w_mm / h_mm
    fn = np.asarray(f_hz) / 1e9 * h_mm
    e0 = eps_eff_static(er, h_mm, w_mm)
    p1 = 0.27488 + (0.6315 + 0.525 / (1 + 0.0157 * fn) ** 20) * u - 0.065683 * np.exp(-8.7513 * u)
    p2 = 0.33622 * (1 - np.exp(-0.03442 * er))
    p3 = 0.0363 * np.exp(-4.6 * u) * (1 - np.exp(-((fn / 38.7) ** 4.97)))
    p4 = 1 + 2.751 * (1 - np.exp(-((er / 15.916) ** 8)))
    p = p1 * p2 * ((0.1844 + p3 * p4) * fn) ** 1.5763
    return er - (er - e0) / (1 + p)


def z0_dispersive(f_hz, er: float = ER, h_mm: float = H, w_mm: float = W):
    """Frequency-dependent Z0 in the power-current form of Bianco et al. (IEEE T-MTT, 1978):
    Z(f) = Z0 (e_eff(f) - 1) / (e_eff0 - 1) * sqrt(e_eff0 / e_eff(f))."""
    e0 = eps_eff_static(er, h_mm, w_mm)
    ef = eps_eff(f_hz, er, h_mm, w_mm)
    return z0_static(er, h_mm, w_mm) * (ef - 1) / (e0 - 1) * np.sqrt(e0 / ef)


def beam_angle_deg(f_hz, n: int = -1, period_mm: float = PERIOD, beta_over_k0=None):
    """Direction of the n-th space harmonic (deg from broadside); NaN where it does not radiate."""
    f_hz = np.asarray(f_hz, dtype=float)
    lam0 = C0 / f_hz * 1e3
    bk = np.sqrt(eps_eff(f_hz)) if beta_over_k0 is None else np.asarray(beta_over_k0)
    s = bk + n * lam0 / period_mm
    return np.where(np.abs(s) < 1, np.degrees(np.arcsin(np.clip(s, -1, 1))), np.nan)


def broadside_freq_hz(n: int = -1, period_mm: float = PERIOD) -> float:
    """Frequency where beta_n = 0 (the open stop-band of a periodic leaky-wave line)."""
    lo, hi = 5e9, 80e9
    for _ in range(80):
        mid = (lo + hi) / 2
        s = np.sqrt(eps_eff(mid)) + n * C0 / mid * 1e3 / period_mm
        lo, hi = (mid, hi) if s < 0 else (lo, mid)
    return (lo + hi) / 2


if __name__ == "__main__":
    print(f"static eps_eff {eps_eff_static(ER, H, W):.4f}, Z0 {z0_static(ER, H, W):.2f} ohm")
    for f in (24e9, 26e9, 28e9, 30e9, 32e9, 34e9, 36e9):
        print(f"{f/1e9:4.0f} GHz  eps_eff {eps_eff(f):.4f}  n=-1 (p=5 mm) {beam_angle_deg(f):7.2f} deg"
              f"  n=-1 (p=2.5 mm) {beam_angle_deg(f, period_mm=SUB_PERIOD):7.2f}")
    print(f"broadside (n=-1, p=5 mm) at {broadside_freq_hz()/1e9:.2f} GHz")
