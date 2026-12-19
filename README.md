# 28 GHz microstrip patch antenna

[![checks](https://github.com/VedaMahi321/mmwave-patch-antenna-28ghz/actions/workflows/checks.yml/badge.svg)](https://github.com/VedaMahi321/mmwave-patch-antenna-28ghz/actions/workflows/checks.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25416840.svg)](https://doi.org/10.5281/zenodo.25416840)

An inset-fed rectangular patch for 28 GHz (5G NR band n257) on a thin low-loss substrate, designed with the
cavity / transmission-line model and checked in Ansys HFSS 2024 R1. The repository contains:

* the design equations as code ([patch/design.py](patch/design.py)), with the same checks implemented again in
  base MATLAB ([matlab/check_patch.m](matlab/check_patch.m)),
* a linear-array model for 1xN patch arrays: progressive-phase steering, grating lobes and scan loss
  ([patch/array.py](patch/array.py)),
* the HFSS impedance results of the single element ([hfss_results/](hfss_results/)),
* a 28 GHz periodic-stub microstrip tile simulated full-wave in openEMS (FDTD), with closed-form and mesh
  checks ([leaky_wave/](leaky_wave/)),
* HFSS runs of published 28 GHz and 60 GHz phased-array designs by the Drexel Wireless Systems Lab, credited
  and kept separate from my own work ([reproduced_designs/](reproduced_designs/)).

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

## Periodic-stub tile in openEMS

A 20 x 8 mm tile: a 1.1 mm microstrip line on RO4350 (er 3.66, tan d 0.004, h 0.508 mm) loaded with six
2.4 x 1.5 mm stubs at x = 2.5, 5, ..., 15 mm, alternating sides of the line, so the same-side period is 5 mm.
The line is fed at x = 0 and left open at x = 20 mm. It was first drawn in HFSS; it is rebuilt here in
[openEMS](https://openems.de) v0.37 (FDTD, MATLAB interface) from that drawing
([lw_tile_sim.m](leaky_wave/lw_tile_sim.m)).

**What reading the original drawing showed.** The stubs sit at z = 0.035 to 0.0685 mm, i.e. buried just above
the ground plane rather than on the top layer with the line. The wave port was only 0.578 mm tall and the
radiation boundary touched the port plane. And with an open far end and only six stubs (about 1.2 wavelengths),
this is a short periodically loaded line with a standing wave, not a matched leaky-wave antenna. Three variants
are therefore simulated: the bare line, the stubs as drawn (buried), and the stubs moved to the top layer.

**Model.** Microstrip port with a 6 mm matched feed running into the absorber at x < 0, reference plane moved
to x = 0; copper as a conducting sheet (5.8e7 S/m, 35 um); 8-cell PML on all sides; near-to-far-field box open
on the feed side; Gaussian pulse 21 to 39 GHz, run until the field energy is 50 dB down. Default mesh 1.7 M cells,
finer mesh (1.5x in every direction) 4.2 M cells.

### Checks before the antenna numbers

| Quantity at 28 GHz | openEMS | Independent value | Agreement |
|---|---|---|---|
| Feed-line e_eff | 3.076 | 3.042 (Kirschning-Jansen dispersion) | 1.1% |
| Feed-line impedance | 56.0 ohm | 53.7 ohm (dispersive power-current Z0) | 4% |
| Static e_eff / Z0 | | 2.855 / 50.4 ohm (Hammerstad-Jensen), 2.85 / 50.2 ohm (own 2-D finite-difference solve) | 0.2% / 0.4% |
| Accepted power vs 1 - abs(S11)^2 | every run, every frequency | | within 0.02 |
| Radiated <= accepted <= incident power, 0 < efficiency <= 1 | every run, every frequency | | yes |

The line impedance from the port (voltage-current definition) sits about 4% above the power-current closed form and
rises with frequency the same way. An early run gave e_eff = 3.5; that came from too coarse a mesh above the strip,
and the antenna results of that run were discarded.

### Results

| Variant | f (GHz) | Directivity (dBi) | Rad. efficiency | Gain (dBi) | Realized gain (dBi) | Beam (deg, xz plane) |
|---|---|---|---|---|---|---|
| Stubs on top | 26 | 8.66 | 0.70 | 7.11 | 4.38 | +1 |
| | 28 | 8.50 | 0.77 | 7.34 | 4.80 | 0 |
| | 30 | 9.30 | 0.78 | 8.19 | 6.18 | -5 |
| | 32 | 9.23 | 0.65 | 7.36 | 3.36 | +9 |
| | 34 | 9.90 | 0.76 | 8.73 | 6.59 | +14 |
| Stubs as drawn (buried) | 28 | 2.58 | 0.27 | -3.14 | -9.27 | (no clear beam) |
| Bare line | 28 | 2.84 | 0.26 | -2.94 | -9.11 | (no clear beam) |

All frequencies and variants: [leaky_wave/results/](leaky_wave/results/).

| | |
|---|---|
| ![S11](leaky_wave/figures/s11.png) | ![pattern](leaky_wave/figures/pattern_xz_top.png) |

* **Buried stubs barely radiate.** Only 0.035 mm above the ground plane they behave like the bare line: efficiency 0.20 to 0.35
  and realized gain -7 to -10 dBi. On the top layer the same stubs give 8.5 to 9.9 dBi directivity and
  0.65 to 0.78 efficiency.
* **Poor match, and it is not the open end.** abs(S11) is -3.5 dB at 28 GHz and never better than -5 dB in
  24 to 36 GHz, so realized gain is 2.5 to 4 dB below gain. Terminating the far end in an ideal matched load (the
  line continued into the absorber, with a second port measuring what arrives) leaves S11 unchanged (-3.57 dB) and
  the load receives at most 3.2% of the incident power (26 to 34 GHz) (S21 -27 dB at 28 GHz). The stub section
  radiates, absorbs or reflects nearly everything before the end of the line, so the mismatch comes from the stubs
  at the input; an input matching section, not a termination, is the next change. With the load, directivity and
  beam barely move (8.4 dBi, realized gain 4.6 dBi, beam -3 deg at 28 GHz).
* **Load-port check.** On the bare line with the same matched load, 91% of the incident power reaches the load,
  S21 is -0.40 dB across 24 to 36 GHz (line loss about 0.2 dB/cm) and S11 is -26 dB, which is the reflection of a
  55 ohm line against the 50 ohm reference.
* **Little frequency scanning.** For an infinite structure with this period the n = -1 space harmonic would point
  at -23 deg at 28 GHz and reach broadside at 34.1 GHz ([theory.py](leaky_wave/theory.py)). The tile is too short
  for that: the beam stays within 15 deg of broadside and moves from -5 deg at 30 GHz to +14 deg at 34 GHz
  ([beam_vs_freq.png](leaky_wave/figures/beam_vs_freq.png)).
* **Mesh convergence.** With the finer mesh, directivity, realized gain and beam direction agree within 0.15 dB and
  1 deg at 26, 28, 30 and 34 GHz. At 32 GHz, which sits on a narrow efficiency dip, directivity moves 0.6 dB,
  realized gain 1.3 dB and the beam 2 deg; numbers at that frequency are less certain.

**Limits.** Simulation only, nothing has been built or measured. The SMA or probe transition is not modelled, the
copper is a thin-sheet model and the substrate values are nominal datasheet values.

```
# MATLAB, with the openEMS MATLAB folder in OPENEMS_MATLAB and a run folder in LW_RUNS
cd leaky_wave; run_one('top', 1)          % also 'as_drawn', 'line', 'top_term', 'line_term'; 1.5 = finer mesh
python -m leaky_wave.export_results <run folder>   # CSVs and figures
python -m leaky_wave.static2d                      # 2-D static check
```

## Simulation study of published 28/60 GHz arrays

[reproduced_designs/](reproduced_designs/) holds my HFSS runs of the Drexel Wireless Systems Lab's 28 GHz
phased array with its beamforming network and their 60 GHz coupler and two-row array (Liu, Bshara, Tekin and
Dandekar, WAMICON 2018, doi 10.1109/WAMICON.2018.8363899). The designs are theirs; only the simulation runs and
screenshots are mine.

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
| Tile: closed-form e_eff and Z0 agree with an own 2-D finite-difference solve (1% / 3%) | yes | |
| Tile: openEMS feed line within 2% (e_eff) and 8% (Z0) of the dispersive closed forms | yes | |
| Tile: power bookkeeping and accepted power vs abs(S11) for every stored run | yes | |
| Tile: default and finer mesh agree (0.2 dB, 2 deg; 32 GHz looser, see above) | yes | |
| Tile: load port reads 91% / -0.4 dB on the bare line; under 5% reaches the load past the stubs | yes | |

```
pip install -r requirements.txt
pytest -q                       # Python checks
python make_figures.py          # figures/
cd matlab; matlab -batch check_patch
```

## License

MIT, see [LICENSE](LICENSE). openEMS (GPL) is used as an external solver; no openEMS code is included.
