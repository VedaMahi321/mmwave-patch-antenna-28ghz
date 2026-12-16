"""Uniform linear array of patches: array factor, progressive-phase steering, scan loss.

Element pattern model: cos^q(theta) (q = 1 is a common fit for a patch in its H-plane).
Mutual coupling is NOT modelled here; it is what the HFSS array runs capture.
"""
from __future__ import annotations

import numpy as np

C0 = 299_792_458.0


def array_factor(theta, n, d_over_lambda, beta):
    """|AF| / N for N elements, spacing d, progressive phase beta (rad). theta from broadside."""
    psi = 2 * np.pi * d_over_lambda * np.sin(theta) + beta
    num = np.sin(n * psi / 2)
    den = n * np.sin(psi / 2)
    out = np.ones_like(psi, dtype=float)
    m = np.abs(den) > 1e-12
    out[m] = np.abs(num[m] / den[m])
    return out


def steer_phase(theta0, d_over_lambda):
    """Progressive phase that puts the main beam at theta0: beta = -k d sin(theta0)."""
    return -2 * np.pi * d_over_lambda * np.sin(theta0)


def pattern_db(theta, n, d_over_lambda, theta0=0.0, q=1.0):
    el = np.clip(np.cos(theta), 1e-9, None) ** q
    p = (el * array_factor(theta, n, d_over_lambda, steer_phase(theta0, d_over_lambda))) ** 2
    return 10 * np.log10(p + 1e-30)


def directivity_db(n, d_over_lambda, theta0=0.0, q=1.0, n_th=4001, n_ph=721):
    """Numerical directivity of (element x AF) over the upper hemisphere, array along x."""
    th = np.linspace(0, np.pi / 2, n_th)
    ph = np.linspace(0, 2 * np.pi, n_ph)
    T, P = np.meshgrid(th, ph, indexing="ij")
    sin_x = np.sin(T) * np.cos(P)                       # direction cosine along the array axis
    psi = 2 * np.pi * d_over_lambda * sin_x + steer_phase(theta0, d_over_lambda)
    with np.errstate(invalid="ignore", divide="ignore"):
        af = np.where(np.abs(np.sin(psi / 2)) > 1e-12, np.sin(n * psi / 2) / (n * np.sin(psi / 2)), 1.0)
    u = (np.cos(T) ** q * af) ** 2
    prad = np.trapezoid(np.trapezoid(u * np.sin(T), ph, axis=1), th)
    i_peak = np.unravel_index(np.argmax(u), u.shape)
    return 10 * np.log10(4 * np.pi * u[i_peak] / prad), np.degrees(T[i_peak])


def gain_toward_db(n, d_over_lambda, theta0, q=1.0, n_th=2001, n_ph=361):
    """Directive gain [dBi] in the steered direction theta0 (in the array-axis plane).

    The array factor peaks exactly at theta0 but the element pattern does not,
    so the beam is pulled slightly towards broadside and the gain towards theta0
    falls. For a linear array the loss follows the element power pattern
    cos^(2q)(theta0) closely; the array factor's own directivity hardly changes.
    """
    th = np.linspace(0, np.pi / 2, n_th)
    ph = np.linspace(0, 2 * np.pi, n_ph)
    T, P = np.meshgrid(th, ph, indexing="ij")
    psi = 2 * np.pi * d_over_lambda * np.sin(T) * np.cos(P) + steer_phase(theta0, d_over_lambda)
    with np.errstate(invalid="ignore", divide="ignore"):
        af = np.where(np.abs(np.sin(psi / 2)) > 1e-12, np.sin(n * psi / 2) / (n * np.sin(psi / 2)), 1.0)
    u = (np.cos(T) ** q * af) ** 2
    prad = np.trapezoid(np.trapezoid(u * np.sin(T), ph, axis=1), th)
    u0 = np.cos(theta0) ** (2 * q)                # AF = 1 exactly at theta0
    return 10 * np.log10(4 * np.pi * u0 / prad)


def grating_lobe_free_scan(d_over_lambda):
    """Largest scan angle with no grating lobe in visible space: sin(theta0) <= 1/(d/lambda) - 1."""
    s = 1 / d_over_lambda - 1
    return 90.0 if s >= 1 else float(np.degrees(np.arcsin(s)))


def hpbw_deg(n, d_over_lambda, theta0=0.0):
    th = np.radians(np.linspace(-90, 90, 36001))
    p = pattern_db(th, n, d_over_lambda, theta0, q=0.0)
    k = int(np.argmax(p))
    above = p >= p[k] - 3.0
    lo = k
    while lo > 0 and above[lo - 1]:
        lo -= 1
    hi = k
    while hi < len(p) - 1 and above[hi + 1]:
        hi += 1
    return float(np.degrees(th[hi] - th[lo]))
