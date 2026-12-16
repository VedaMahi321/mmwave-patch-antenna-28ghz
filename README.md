# 28 GHz microstrip patch antenna

[![checks](https://github.com/VedaMahi321/mmwave-patch-antenna-28ghz/actions/workflows/checks.yml/badge.svg)](https://github.com/VedaMahi321/mmwave-patch-antenna-28ghz/actions/workflows/checks.yml)

An inset-fed rectangular patch for 28 GHz (5G NR band n257) on a thin low-loss substrate, designed with the
cavity / transmission-line model and checked in Ansys HFSS 2024 R1. The repository contains:

* the design equations as code ([patch/design.py](patch/design.py)), with the same checks implemented again in
  base MATLAB ([matlab/check_patch.m](matlab/check_patch.m)),
* a linear-array model for 1xN patch arrays: progressive-phase steering, grating lobes and scan loss
  ([patch/array.py](patch/array.py)),
* the HFSS impedance results of the single element ([hfss_results/](hfss_results/)).

## Design

Substrate: er = 2.2, h = 0.254 mm (a Rogers RT/duroid 5880-class laminate). Equations from Balanis,
*Antenna Theory*, 4th ed., chapter 14, and Pozar, *Microwave Engineering*, 4th ed., section 3.8.

| Step | Equation | Result at 28 GHz |
|---|---|---|
| Width | W = c / (2 f) * sqrt(2 / (er + 1)) | 4.232 mm |
| Effective permittivity | e_eff = (er+1)/2 + (er-1)/2 (1 + 12 h/W)^-1/2 | 2.0575 |
| Fringing extension | Hammerstad dL (Balanis 14-2) | 0.133 mm |
| Length | L = c / (2 f sqrt(e_eff)) - 2 dL | 3.466 mm |
| Edge resistance | R_edge = 1 / (2 (G1 + G12)), slot conductances integrated numerically | 240.5 ohm |
| Inset depth for 50 ohm | y0 = (L / pi) acos(sqrt(50 / R_edge)) | 1.211 mm |
| 50 ohm feed width | Pozar synthesis (3.197) | 0.783 mm |

```
python -m patch.design      # prints the table above for any f, er, h
```

## HFSS result: single element

Wave-port-fed model in HFSS 2024 R1, perfect-conductor patch and ground, 26 to 30 GHz sweep.

| | |
|---|---|
| ![geometry](hfss_results/geometry_28ghz.png) | ![S11](hfss_results/s11_28ghz.png) |

* |S11| minimum **-31 dB at 28.02 GHz**, so the analytic dimensions land within 0.1% of the target frequency.
* -10 dB impedance bandwidth about **27.82 to 28.22 GHz (~400 MHz, 1.4%)**, as expected for an electrically
  thin substrate (h = 0.024 wavelength).
* |Z11| passes through about 34 dB-ohm (~50 ohm) at the match ([z11_28ghz.png](hfss_results/z11_28ghz.png)).

**Not included yet.** The radiation-pattern runs of the single element and the 1x2 / 1x4 array runs are not
published here. Their realized-gain and efficiency values are non-physical (for example realized gain far above
what four patches can give), which points to a port-excitation or normalisation setting in those runs. They will be
re-run before any gain, efficiency or steering number is reported. The HFSS project file itself is not included.

## Array model (analytic, no mutual coupling)

For N elements spaced d with progressive phase beta, AF(theta) = sin(N psi / 2) / (N sin(psi / 2)),
psi = k d sin(theta) + beta. Steering to theta0 needs beta = -k d sin(theta0). There is no grating lobe in visible space
while d / lambda <= 1 / (1 + |sin theta0|).

| | |
|---|---|
| ![steering](figures/array_1x4_steering.png) | ![grating lobes](figures/grating_lobes.png) |

![scan loss](figures/scan_loss.png)

Mutual coupling, the feed network and the finite ground are what the full-wave array runs are for; this model
gives the target the HFSS results should be compared with.

## Checks

| Check | Python | MATLAB |
|---|---|---|
| Balanis Example 14.1 (er 2.2, h 1.588 mm, 10 GHz): W 1.186 cm, e_eff 1.972, dL 0.081 cm, L 0.906 cm | yes | yes |
| Designed length resonates at the design frequency (round trip) | yes | yes |
| Inset depth gives exactly 50 ohm under R(y) = R_edge cos^2(pi y / L) | yes | yes |
| Microstrip synthesis and analysis agree within 2% (35 to 100 ohm, three substrates) | yes | yes |
| Steered beam peaks at the requested angle (0, 15, 30, 45 deg) | yes | yes |
| Directivity of N half-space isotropic elements at lambda/2 equals 2N | yes | yes |
| Grating-lobe rule; HPBW of an 8-element array matches 0.886 * 2/N rad | yes | |
| Scan loss grows with angle and stays below the element pattern alone | yes | |

```
pip install -r requirements.txt
pytest -q                       # Python checks
python make_figures.py          # figures/
cd matlab; matlab -batch check_patch
```

## License

MIT, see [LICENSE](LICENSE).
