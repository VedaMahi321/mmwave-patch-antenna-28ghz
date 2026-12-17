"""Checks for the periodic-stub tile: closed forms, an independent 2-D solve, and the stored openEMS results."""
import csv
from pathlib import Path

import numpy as np
import pytest

from leaky_wave import static2d, theory

RES = Path(__file__).resolve().parents[1] / "leaky_wave" / "results"


def test_closed_form_matches_2d_static_solve():
    e, z = static2d.line(theory.ER, theory.H, theory.W, 0.0635)
    assert abs(e / theory.eps_eff_static(theory.ER, theory.H, theory.W) - 1) < 0.01
    assert abs(z / theory.z0_static(theory.ER, theory.H, theory.W) - 1) < 0.03


def test_static_model_matches_repo_microstrip_formula():
    from patch.design import microstrip_z0
    assert abs(theory.z0_static(3.66, 0.508, 1.1) / microstrip_z0(1.1e-3, 3.66, 0.508e-3) - 1) < 0.01


def test_dispersion_limits():
    e0 = theory.eps_eff_static(theory.ER, theory.H, theory.W)
    assert abs(theory.eps_eff(1e6) - e0) < 1e-3                 # static limit
    f = np.linspace(1e9, 40e9, 50)
    ef = theory.eps_eff(f)
    assert np.all(np.diff(ef) > 0) and ef[-1] < theory.ER       # rises towards er, never reaches it


def test_floquet_beam_direction():
    fb = theory.broadside_freq_hz()
    assert abs(theory.beam_angle_deg(fb)) < 0.1
    assert theory.beam_angle_deg(28e9) < 0 < theory.beam_angle_deg(36e9)    # backward below broadside, forward above
    assert np.isnan(theory.beam_angle_deg(28e9, period_mm=theory.SUB_PERIOD))  # 2.5 mm period alone cannot radiate


def _rows(name):
    path = RES / name
    if not path.exists():
        pytest.skip(f"{name} not generated")
    with path.open() as fh:
        return list(csv.DictReader(fh))


def _ff(variant):
    return [r for r in _rows("farfield_summary.csv") if r["variant"] == variant]


def _s11_at(variant, f_ghz):
    rows = _rows(f"s11_{variant}.csv")
    return min(rows, key=lambda r: abs(float(r["f_GHz"]) - f_ghz))


@pytest.mark.parametrize("variant", ["line", "top", "top_fine", "as_drawn", "top_term", "line_term"])
def test_energy_bookkeeping(variant):
    rows = _ff(variant)
    if not rows:
        pytest.skip(f"{variant} not in results")
    for r in rows:
        prad, pacc, pinc = float(r["P_rad_W"]), float(r["P_acc_W"]), float(r["P_inc_W"])
        pload = float(r.get("P_load_W") or 0)
        assert 0 < prad and prad + pload <= pacc * 1.01 and pacc <= pinc   # radiated + load <= accepted
        assert 0 < float(r["rad_eff"]) <= 1
        assert float(r["G_realized_dBi"]) <= float(r["G_dBi"]) <= float(r["D_dBi"]) + 1e-9
        s = 10 ** (float(_s11_at(variant, float(r["f_GHz"]))["s11_dB"]) / 20)
        assert abs(pacc / pinc - (1 - s ** 2)) < 0.02                      # accepted power agrees with |S11|


def test_feed_line_matches_closed_form():
    r = _s11_at("line", 28.0)
    assert abs(float(r["port_eps_eff"]) / theory.eps_eff(28e9) - 1) < 0.02
    assert abs(float(r["port_ZL_re"]) / theory.z0_dispersive(28e9) - 1) < 0.08


def test_mesh_convergence_top():
    fine = {r["f_GHz"]: r for r in _ff("top_fine")}
    if not fine:
        pytest.skip("finer-mesh run not in results")
    for r in _ff("top"):
        g = fine[r["f_GHz"]]
        # 32 GHz sits on a narrow dip in efficiency that is still mesh-sensitive (stated in the README)
        tol_d, tol_g = (0.8, 1.5) if float(r["f_GHz"]) == 32 else (0.2, 0.2)
        assert abs(float(r["D_dBi"]) - float(g["D_dBi"])) < tol_d
        assert abs(float(r["G_realized_dBi"]) - float(g["G_realized_dBi"])) < tol_g
        assert abs(float(r["theta_peak_xz_deg"]) - float(g["theta_peak_xz_deg"])) <= 2


def test_load_port_on_bare_line():
    # matched load on the plain line: nearly all power reaches it, loss about 0.2 dB/cm over 20 mm
    for f in (24.0, 28.0, 32.0, 36.0):
        r = _s11_at("line_term", f)
        assert -0.6 < float(r["s21_dB"]) < -0.25
        assert float(r["s11_dB"]) < -20


def test_stub_section_lets_almost_nothing_reach_the_load():
    for r in _ff("top_term"):
        assert float(r["P_load_W"]) / float(r["P_inc_W"]) < 0.05
    assert abs(float(_s11_at("top_term", 28.0)["s11_dB"]) - float(_s11_at("top", 28.0)["s11_dB"])) < 0.5
