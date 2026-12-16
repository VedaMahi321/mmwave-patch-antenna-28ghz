"""Figures from the analytical models (no HFSS needed)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from patch import array as A, design as D

p = D.design()
th = np.radians(np.linspace(-90, 90, 3601))

fig, ax = plt.subplots(figsize=(7, 4))
for t0 in (0, 15, 30, 45):
    ax.plot(np.degrees(th), A.pattern_db(th, 4, 0.5, np.radians(t0)), label=f"steered to {t0} deg")
ax.set_ylim(-40, 2); ax.set_xlabel("angle from broadside [deg]"); ax.set_ylabel("normalised power [dB]")
ax.set_title("1x4 array, d = lambda/2, cos(theta) element (no coupling)"); ax.grid(alpha=.3); ax.legend()
fig.tight_layout(); fig.savefig("figures/array_1x4_steering.png", dpi=140)

fig, ax = plt.subplots(figsize=(7, 4))
scan = np.arange(0, 61, 5)
for n in (2, 4, 8):
    g0 = A.gain_toward_db(n, 0.5, 0.0)
    ax.plot(scan, [g0 - A.gain_toward_db(n, 0.5, np.radians(s)) for s in scan], "o-", label=f"N = {n}")
ax.plot(scan, -20 * np.log10(np.cos(np.radians(scan))), "k--", label="element power pattern alone")
ax.set_xlabel("scan angle theta0 [deg]"); ax.set_ylabel("gain loss towards theta0 [dB]")
ax.set_title("Scan loss, cos(theta) element field, d = lambda/2, no coupling"); ax.grid(alpha=.3); ax.legend()
fig.tight_layout(); fig.savefig("figures/scan_loss.png", dpi=140)

fig, ax = plt.subplots(figsize=(7, 4))
for dl in (0.4, 0.5, 0.6, 0.7, 0.8):
    ax.plot(np.degrees(th), A.pattern_db(th, 4, dl, np.radians(40), q=0.0), label=f"d = {dl} lambda")
ax.set_ylim(-40, 2); ax.set_xlabel("angle [deg]"); ax.set_ylabel("|AF|^2 [dB]")
ax.set_title("1x4 steered to 40 deg: grating lobe appears above d = 0.61 lambda")
ax.grid(alpha=.3); ax.legend(); fig.tight_layout(); fig.savefig("figures/grating_lobes.png", dpi=140)
print(p.table()); print("grating-lobe-free scan at d=0.6:", round(A.grating_lobe_free_scan(0.6), 1), "deg")
