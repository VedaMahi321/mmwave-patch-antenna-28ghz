import numpy as np
import pytest
from patch import design as D
from patch import array as A


def test_balanis_example_14_1():
    # Balanis 4th ed., Example 14.1: er=2.2, h=0.1588 cm, fr=10 GHz.
    f, er, h = 10e9, 2.2, 0.1588e-2
    w = D.width(f, er)
    ee = D.eps_eff(er, h, w)
    dl = D.delta_l(h, w, ee)
    l = D.length(f, er, h, w)
    assert w == pytest.approx(1.186e-2, abs=0.002e-2)
    assert ee == pytest.approx(1.972, abs=0.002)
    assert dl == pytest.approx(0.081e-2, abs=0.002e-2)
    assert l == pytest.approx(0.906e-2, abs=0.003e-2)


def test_resonance_round_trip():
    p = D.design()
    assert p.f_check == pytest.approx(p.f, rel=1e-9)


def test_microstrip_synthesis_round_trip():
    for er, h in ((2.2, 0.254e-3), (3.66, 0.508e-3), (4.4, 1.6e-3)):
        for z0 in (35.0, 50.0, 75.0, 100.0):
            w = D.microstrip_width(z0, er, h)
            assert D.microstrip_z0(w, er, h) == pytest.approx(z0, rel=0.02)


def test_inset_gives_50_ohm():
    p = D.design()
    r = p.R_edge * np.cos(np.pi * p.y0 / p.L) ** 2
    assert r == pytest.approx(50.0, rel=1e-9)
    assert 0 < p.y0 < p.L / 2


def test_array_broadside_and_steering():
    th = np.radians(np.linspace(-90, 90, 18001))
    for theta0 in (0, 15, 30, 45):
        p = A.pattern_db(th, 4, 0.5, np.radians(theta0), q=0.0)
        assert np.degrees(th[np.argmax(p)]) == pytest.approx(theta0, abs=0.05)


def test_uniform_array_directivity_isotropic_elements():
    # N isotropic elements at lambda/2 over the full sphere: D = N exactly.
    # Here elements radiate into a half space (cos^0 over the upper hemisphere),
    # which doubles it: D = 2N.
    for n in (2, 4, 8):
        d, _ = A.directivity_db(n, 0.5, q=0.0, n_th=2001, n_ph=361)
        assert d == pytest.approx(10 * np.log10(2 * n), abs=0.1)


def test_grating_lobe_rule():
    assert A.grating_lobe_free_scan(0.5) == 90.0
    assert A.grating_lobe_free_scan(0.7) == pytest.approx(np.degrees(np.arcsin(1 / 0.7 - 1)), abs=1e-9)


def test_hpbw_broadside_matches_formula():
    # uniform array, d = lambda/2: HPBW ~ 0.886 * 2 / N rad (large N); exact at N=8 within 3%
    assert A.hpbw_deg(8, 0.5) == pytest.approx(np.degrees(0.886 * 2 / 8), rel=0.03)


def test_scan_loss_bounded_by_element_pattern():
    # Linear array: the loss towards theta0 grows with scan but stays below the element
    # power pattern alone, because the steered cone keeps most of the radiated power.
    g0 = A.gain_toward_db(8, 0.5, 0.0)
    losses = [g0 - A.gain_toward_db(8, 0.5, np.radians(s)) for s in (0, 20, 40, 60)]
    assert losses[0] == pytest.approx(0.0, abs=1e-9)
    assert all(b > a for a, b in zip(losses, losses[1:]))
    for s, l in zip((20, 40, 60), losses[1:]):
        assert l < -20 * np.log10(np.cos(np.radians(s)))
