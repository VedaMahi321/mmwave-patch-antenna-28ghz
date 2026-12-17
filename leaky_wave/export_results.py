"""Turn the openEMS result.mat files into the CSVs and figures kept in the repository.

    python -m leaky_wave.export_results <run folder>

Reads <run_root>/<variant>_rf<r>/result.mat (written by lw_tile_sim.m) and writes
leaky_wave/results/*.csv and leaky_wave/figures/*.png.
"""
from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from . import theory

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
FIG = HERE / "figures"
RUNS = {"line": "line_rf1", "as_drawn": "as_drawn_rf1", "top": "top_rf1", "top_fine": "top_rf1.5",
        "top_term": "top_term_rf1", "line_term": "line_term_rf1"}


def load(run_root: Path, name: str) -> dict:
    m = loadmat(run_root / name / "result.mat", squeeze_me=True, struct_as_record=False)["res"]
    return {k: getattr(m, k) for k in m._fieldnames}


def write_csv(path: Path, header: list[str], rows) -> None:
    with path.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in r])


def main(run_root: str) -> None:
    run_root = Path(run_root)
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    data = {k: load(run_root, v) for k, v in RUNS.items() if (run_root / v / "result.mat").exists()}

    # S11 and input impedance, all variants
    for k, d in data.items():
        f = np.atleast_1d(d["f"])
        s = np.atleast_1d(d["s11"])
        z = np.atleast_1d(d["zin"])
        zl = np.atleast_1d(d["ZL"])
        beta = np.atleast_1d(d["beta"])
        s21 = np.atleast_1d(d["s21"]) if "s21" in d else np.full(f.shape, np.nan)
        write_csv(RES / f"s11_{k}.csv", ["f_GHz", "s11_dB", "s11_phase_deg", "zin_re", "zin_im",
                                         "port_ZL_re", "port_eps_eff", "s21_dB"],
                  [(fi / 1e9, 20 * np.log10(abs(si)), np.degrees(np.angle(si)), zi.real, zi.imag,
                    zli.real, (bi.real * theory.C0 / (2 * np.pi * fi)) ** 2,
                    20 * np.log10(abs(ti)) if np.isfinite(ti) else "")
                   for fi, si, zi, zli, bi, ti in zip(f, s, z, zl, beta, s21)])

    # far-field summary, all variants
    rows = []
    for k, d in data.items():
        for i, ff in enumerate(np.atleast_1d(d["ff"])):
            rows.append((k, ff / 1e9, 10 * np.log10(np.atleast_1d(d["Dmax"])[i]),
                         np.atleast_1d(d["eff_rad"])[i], np.atleast_1d(d["G_dBi"])[i],
                         np.atleast_1d(d["Greal_dBi"])[i], np.atleast_1d(d["theta_peak_xz"])[i],
                         np.atleast_1d(d["Prad"])[i], np.atleast_1d(d["Pacc_ff"])[i],
                         np.atleast_1d(d["Pinc_ff"])[i],
                         np.atleast_1d(d["Pload_ff"])[i] if "Pload_ff" in d else 0.0, int(d["ncells"])))
    write_csv(RES / "farfield_summary.csv",
              ["variant", "f_GHz", "D_dBi", "rad_eff", "G_dBi", "G_realized_dBi", "theta_peak_xz_deg",
               "P_rad_W", "P_acc_W", "P_inc_W", "P_load_W", "fdtd_cells"], rows)

    # xz-plane directivity patterns
    for k, d in data.items():
        th = np.atleast_1d(d["theta"])
        dxz = np.atleast_2d(d["D_xz"])
        dyz = np.atleast_2d(d["D_yz"])
        ffs = np.atleast_1d(d["ff"]) / 1e9
        hdr = ["theta_deg"] + [f"D_xz_{f:g}GHz_dBi" for f in ffs] + [f"D_yz_{f:g}GHz_dBi" for f in ffs]
        write_csv(RES / f"pattern_{k}.csv", hdr,
                  [(t, *10 * np.log10(np.maximum(dxz[i], 1e-12)), *10 * np.log10(np.maximum(dyz[i], 1e-12)))
                   for i, t in enumerate(th)])

    plots(data)


def plots(data: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = {"line": "bare line (no stubs)", "as_drawn": "stubs as drawn (buried, z = 0.05 mm)",
             "top": "stubs on the top layer", "top_fine": "stubs on top, finer mesh",
             "top_term": "stubs on top, matched load at the far end",
             "line_term": "bare line, matched load (port check)"}
    fig, ax = plt.subplots(figsize=(7, 4))
    for k, d in data.items():
        ax.plot(np.atleast_1d(d["f"]) / 1e9, 20 * np.log10(abs(np.atleast_1d(d["s11"]))),
                "--" if k == "top_fine" else "-", label=names[k])
    ax.axhline(-10, color="0.5", lw=0.8)
    ax.set(xlabel="frequency (GHz)", ylabel="|S11| (dB)", title="Periodic-stub tile, openEMS FDTD")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "s11.png", dpi=150)
    plt.close(fig)

    for k in ("top", "as_drawn", "top_term"):
        if k not in data:
            continue
        d = data[k]
        th = np.atleast_1d(d["theta"])
        fig, ax = plt.subplots(figsize=(7, 4))
        for i, f in enumerate(np.atleast_1d(d["ff"])):
            ax.plot(th, 10 * np.log10(np.maximum(np.atleast_2d(d["D_xz"])[:, i], 1e-6)), label=f"{f/1e9:g} GHz")
        ax.set(xlim=(-90, 90), ylim=(-20, None), xlabel="theta from broadside in the xz plane (deg)",
               ylabel="directivity (dBi)", title=f"xz-plane pattern, {names[k]}")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG / f"pattern_xz_{k}.png", dpi=150)
        plt.close(fig)

    if "top" in data:
        d = data["top"]
        ff = np.atleast_1d(d["ff"])
        fg = np.linspace(24e9, 36e9, 200)
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.plot(fg / 1e9, theory.beam_angle_deg(fg), label="infinite-period estimate (n = -1, p = 5 mm)")
        ax.plot(ff / 1e9, np.atleast_1d(d["theta_peak_xz"]), "o", label="openEMS peak (stubs on top)")
        ax.set(xlabel="frequency (GHz)", ylabel="beam direction (deg from broadside)",
               title="Frequency scanning")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG / "beam_vs_freq.png", dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("LW_RUNS", "lw_runs"))
