# Simulation study of published 28 GHz and 60 GHz phased-array designs

**The designs in this folder are not mine.** They are the 28 GHz and 60 GHz phased-array projects published by
the Drexel Wireless Systems Lab:

* HFSS projects: [drexelwireless/HFSS-Design-Files](https://github.com/drexelwireless/HFSS-Design-Files)
  (`5G/PhaseArray28GHz.aedt`, `5G/PhaseArray_60GHz.aedt`).
* Paper: Liu, Bshara, Tekin and Dandekar, IEEE Wireless and Microwave Technology Conference (WAMICON) 2018,
  doi: [10.1109/WAMICON.2018.8363899](https://doi.org/10.1109/WAMICON.2018.8363899).

All credit for the geometry, the beamforming network and the coupler goes to those authors. The Drexel
repository has no licence file, so their project files are **not** copied here; download them from the link above.

## What I did

I opened their projects in Ansys HFSS 2024 R1, ran the frequency sweeps and far-field setups, and read the
S-parameters and 3-D gain. The images below are screenshots from those runs. I have not changed the designs, and
I have not compared these numbers line by line with the values in the paper, so treat them as my simulation runs,
not as a check of the published results. Nothing here was fabricated or measured.

## 28 GHz array with planar beamforming network

| | |
|---|---|
| ![elements](figures/28ghz_antenna_elements.png) | ![array](figures/28ghz_array_with_beamformer.png) |
| Four printed antenna elements on their own substrate | Full model: the four elements fed through a substrate-integrated (via-wall) beamforming network |

| | |
|---|---|
| ![gain](figures/28ghz_array_gain_3d.png) | ![reflection](figures/28ghz_array_reflection.png) |
| 3-D total gain, peak 8.93 dB, for the port excitation saved in the project | Port reflection S11 and S22: below -10 dB from about 25 to 32 GHz (-19.5 dB at 28.4 GHz) |

The reflection sweep uses 0.5 GHz steps, so the sharp dip near 27 GHz is not resolved; the curve between points
is straight-line interpolation.

## 60 GHz coupler and two-row series-fed array

| | |
|---|---|
| ![coupler](figures/60ghz_coupler.png) | ![layout](figures/60ghz_board_layout.png) |
| Coupler section (design `coupler`) | Top view of the full 60 GHz board: coupler, series-fed patch rows and test structures |

| | |
|---|---|
| ![gain60](figures/60ghz_2row_array_gain_3d.png) | ![s60](figures/60ghz_2row_array_s_parameters.png) |
| Two-row array (design `2rowarray`): 3-D total gain, peak 16.44 dB | S11 dips to -18.5 dB near 59.8 GHz with narrow bands below -10 dB; S21 stays below -20 dB |

## What these runs show and what they do not

* They show working use of HFSS on multi-port mmWave models: wave ports, frequency sweeps, far-field gain and
  S-parameter post-processing.
* They do not show my own antenna design. My own work in this repository is the 28 GHz patch in
  [../patch](../patch) and the periodic-stub tile in [../leaky_wave](../leaky_wave).
