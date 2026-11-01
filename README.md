# XBeach-CohesiveSediment

**An Open-Source Morphodynamic Extension of XBeach for Cohesive Soft Clay Scour Modeling**

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Fortran](https://img.shields.io/badge/Language-Fortran_90-orange.svg)](https://fortran-lang.org)
[![NetCDF](https://img.shields.io/badge/I%2FO-NetCDF-brightgreen.svg)](https://www.unidata.ucar.edu/software/netcdf/)

---

## Overview

**XBeach-CohesiveSediment** is an open-source extension developed on the stable codebase of **XBeach v1.24 (Kingsday release / SVN revision 5583, Deltares)**, extending its capabilities from cohesionless sands to **deep marine soft clays and cohesive sediments**.

While standard XBeach (v1.24) relies on non-cohesive sediment transport formulations (Soulsby–van Rijn based on grain diameter $D_{50}$ and the Shields curve), this extension implements a fully coupled cohesive sediment constitutive framework into the depth-averaged shallow-water solver. This enables project-scale, storm-duration simulations of cohesive seabed morphodynamics and localized scour around marine infrastructure under combined tidal currents and phase-resolving non-hydrostatic waves.
This repository provides the complete modified source code, compilation scripts, and four-tier verification and benchmark evaluation hierarchy described in:

> **"Cohesive Soft Clay Scour Around Offshore Caissons Under Wave–Current Interaction Using Extended XBeach"**  
> *Ocean Engineering* (Elsevier).

---

## Key Model Features

1. **Partheniades (1965) Surface Erosion Law**: Parameterizes inter-particle electrochemical detachment governed by excess bed shear stress:
   $$E = M_{\mathrm{ero}} \left(\frac{\tau_{\mathrm{b}}}{\tau_{\mathrm{ce}}} - 1\right) \quad \text{for } \tau_{\mathrm{b}} > \tau_{\mathrm{ce}}$$

2. **Krone (1962) Floc Deposition Formulation**: Represents the probability of settling floc adhesion under decelerating slack-water flows:
   $$D = w_{\mathrm{s}} \, c_{\mathrm{b}} \left(1 - \frac{\tau_{\mathrm{b}}}{\tau_{\mathrm{cd}}}\right) \quad \text{for } \tau_{\mathrm{b}} < \tau_{\mathrm{cd}}$$

3. **Sanford & Maa (2001) Depth-Hardening Resistance**: Captures self-weight consolidation through an exponential increase in critical shear stress with scour depth, producing an asymptotic self-limiting scour regime:
   $$\tau_{\mathrm{ce}}(z) = \tau_{\mathrm{ce},0} \exp(\beta z_{\mathrm{scour}})$$

4. **Continuous Additive Mass Erosion**: Activates accelerated bulk remobilization when storm-induced bed shear stress exceeds the macroscopic shear resistance of the consolidated clay matrix. The surface branch supplies the baseline term of the mass-erosion branch, so both branches join continuously at $\tau_{\mathrm{b}} = \tau_{\mathrm{mw}}$:
   $$E = \begin{cases} M_{\mathrm{ero}} \left(\dfrac{\tau_{\mathrm{b}}}{\tau_{\mathrm{ce}}} - 1\right), & \tau_{\mathrm{ce}} < \tau_{\mathrm{b}} < \tau_{\mathrm{mw}} \\[6pt] M_{\mathrm{ero}} \left(\dfrac{\tau_{\mathrm{mw}}}{\tau_{\mathrm{ce}}} - 1\right) + M_{\mathrm{mw}} \left(\dfrac{\tau_{\mathrm{b}} - \tau_{\mathrm{mw}}}{\tau_{\mathrm{mw}}}\right), & \tau_{\mathrm{b}} \ge \tau_{\mathrm{mw}} \end{cases}$$

   **Parameter monotonicity ordering.** The coefficients must satisfy
   $$\frac{M_{\mathrm{mw}}}{M_{\mathrm{ero}}} \ge \frac{\tau_{\mathrm{mw}}}{\tau_{\mathrm{ce}}}$$
   so the erosion rate is non-decreasing across $\tau_{\mathrm{mw}}$. This constraint keeps accelerated failure ordered with respect to the surface branch.

   **Hysteretic non-transport deadband.** The stress interval $\tau_{\mathrm{cd}} < \tau_{\mathrm{b}} < \tau_{\mathrm{ce}}$ forms a hysteretic non-transport deadband. Neither erosion nor deposition acts inside it, so the bed state depends on the loading path.

   **Asymptotic strength cap.** Because $\tau_{\mathrm{ce}}(z)$ hardens exponentially, bulk remobilization stops where local strength reaches the mobilization threshold:
   $$z^{*} = \frac{1}{\beta} \ln\!\left(\frac{\tau_{\mathrm{mw}}}{\tau_{\mathrm{ce},0}}\right)$$
   This cap bounds the depth of mass erosion. For $\beta = 0$ the strength profile is uniform and no finite cap exists.

5. **Integrated NetCDF Output**: Standardized global exports of cohesive erosion rate (`ero_coh`), deposition flux (`depo_coh`), and evolved bed strength (`tau_c_bed`) alongside hydrodynamics (`taubx`, `tauby`, `zs`) for downstream structural-geotechnical coupling.

---

## Cohesive Parameter Reference

Activate the cohesive module by setting `sedtype = 1` in `params.txt`. The following parameters are introduced:

| Parameter | Type | Default | Unit | Indicative Marine Clay Range | Description |
|---|---|---|---|---|---|
| `sedtype` | Integer | `0` | - | `1` | Sediment type: `0` = non-cohesive sand (standard XBeach); `1` = cohesive sediment |
| `tau_ce` | Real | `0.30` | Pa | $0.1\text{--}1.2$ | Critical erosion shear stress at initial bed surface $\tau_{\mathrm{ce},0}$ |
| `M_ero` | Real | `1.0e-4` | kg/m²/s | $10^{-5}\text{--}10^{-3}$ | Surface erodibility rate coefficient |
| `tau_cd` | Real | `0.05` | Pa | $0.02\text{--}0.25$ | Critical deposition shear stress ($\tau_{\mathrm{cd}} < \tau_{\mathrm{ce}}$) |
| `ws_mud` | Real | `1.0e-3` | m/s | $10^{-4}\text{--}5 \times 10^{-3}$ | Flocculated settling velocity in seawater |
| `beta_tc` | Real | `0.0` | m⁻¹ | $0.5\text{--}15.0$ | Bed-hardening rate parameter ($\beta = 0$ for uniform strength profile) |
| `tau_mw` | Real | `0.0` | Pa | $1.5\text{--}5.0$ | Critical mass-erosion shear stress threshold ($0$ = deactivated) |
| `M_mw` | Real | `0.0` | kg/m²/s | $10^{-4}\text{--}10^{-2}$ | Mass-erosion rate coefficient ($M_{\mathrm{mw}} \gg M_{\mathrm{ero}}$) |

---

## Building and Installation

### Prerequisites (Ubuntu / Debian / WSL2)

```bash
sudo apt update
sudo apt install -y gfortran autoconf automake libtool make pkg-config \
                    libnetcdf-dev libnetcdff-dev python3 python3-pip
pip3 install mako
```

### Compilation

```bash
# 1. Generate Fortran parameter and variable headers
python3 scripts/generate.py

# 2. Configure with NetCDF-Fortran support
./configure --with-netcdf NETCDF_FORTRAN_CFLAGS='-I/usr/include -I/usr/include/hdf5/serial'

# 3. Compile the executable
make -j$(nproc)
```

The compiled binary will be located at `src/xbeach/xbeach`.

Verify compilation:
```bash
./src/xbeach/xbeach --version
```

---

## Verification and Benchmark Evaluation Hierarchy

Test cases implementing the four-tier verification and benchmark evaluation hierarchy are located in `tests/`:

### Level 1: Analytical Verification (`tests/L1_analytical/`)
Verifies arithmetic exactness against closed-form analytical solutions for single-threshold and dual-threshold erosion branching.
```bash
cd tests/L1_analytical
python3 make_L1.py
# Run model
../../src/xbeach/xbeach
# Verify analytical compliance
python3 check_L1.py
```

### Level 2: 1D Flume Hydro-Morphodynamic Consistency (`tests/L2_1D_flume/`)
Validates continuous hydrodynamic coupling, slope-driven shear stress calculation, and suspended sediment advection–deposition equilibrium.
```bash
cd tests/L2_1D_flume
python3 make_L2.py
../../src/xbeach/xbeach
python3 check_L2.py
```

### Level 3: 2D Obstacle Scour (`tests/L3_obstacle_scour/`)
Evaluates spatial flow contraction, obstacle flank corner shear amplification, localized scour pit development, and non-erodible structural boundaries.
```bash
cd tests/L3_obstacle_scour
python3 make_L3.py
../../src/xbeach/xbeach
python3 check_L3.py
```

### Level 4: Offshore Caisson Scour Benchmark (`tests/L4_offshore_caisson/`)
Demonstrates engineering-scale scour around an offshore gravity-base foundation under:
- **L4a**: Tidal current baseline
- **L4b**: Combined wave–current interaction using the non-hydrostatic solver (`wavemodel = 2`)
- **L4_nc**: Cohesionless sand benchmark using standard XBeach Soulsby–van Rijn relations
```bash
cd tests/L4_offshore_caisson
# Run sub-cases in their respective folders
cd L4a_tide && ../../../src/xbeach/xbeach && cd ..
cd L4b_wave && ../../../src/xbeach/xbeach && cd ..
cd L4_noncohesive && ../../../src/xbeach/xbeach && cd ..
# Plot comparative figures (generates Fig. 5, Fig. 6, Fig. 7)
python3 plot_L4_figures.py
```

### Full Paper Figure Reproduction (Figures 1–9)
In addition to automated numerical verification, publication-quality 600-dpi figure reproduction scripts matching *Ocean Engineering* format (`oe_style.py`) are provided:
- **Fig. 1**: Code architecture and morphodynamic feedback flowchart (`python3 tests/plot_Fig1_flowchart.py`)
- **Fig. 2**: L1 analytical unit-test verification curves (`python3 tests/L1_analytical/plot_L1.py`)
- **Fig. 3**: L2 1D flume hydrodynamic-morphodynamic consistency (`python3 tests/L2_1D_flume/plot_L2.py`)
- **Fig. 4**: L3 2D obstacle scour pit and transects (`python3 tests/L3_obstacle_scour/plot_L3.py`)
- **Figs. 5–7**: L4 caisson scour under tide and wave–current forcing (`python3 tests/L4_offshore_caisson/plot_L4_figures.py`)
- **Fig. 8**: Parametric sensitivity sweeps for $\beta$, $M_{\mathrm{ero}}$, and $\tau_{\mathrm{cd}}$ (`python3 tests/sensitivity/plot_Fig8_sensitivity.py`)
- **Fig. 9**: Buckingham $\Pi$ dimensionless scaling curves and analytical equilibrium law [Eq. (10)] (`python3 tests/sensitivity/plot_Fig9_dimensionless.py`)
All output images are saved to `tests/figures/`.

---

## Repository Structure

```
XBeach-CohesiveSediment/
├── src/                    # Fortran source code
│   ├── xbeach/             # Main executable driver (xbeach.F90)
│   └── xbeachlibrary/      # Core numerical library
│       ├── params.def      # Cohesive parameter definitions (sedtype, tau_ce, M_ero, ...)
│       ├── variables.def   # Cohesive spatial field definitions (tau_c_bed, ero_coh, depo_coh)
│       ├── initialize.F90  # Startup consistency validation & memory allocation (sed_init)
│       └── morphevolution.F90 # Dynamic strength hardening & cohesive flux evaluation (transus)
├── tests/                  # Four-tier verification suite & full figure reproduction (Figs 1–9)
│   ├── oe_style.py         # Publication figure styling helper module
│   ├── figures/            # Output folder for generated 600-dpi publication figures
│   ├── plot_Fig1_flowchart.py # Fig. 1 conceptual workflow flowchart
│   ├── L1_analytical/      # Tier 1: arithmetic verification & Fig. 2 plot script
│   ├── L2_1D_flume/        # Tier 2: 1D flume coupling & Fig. 3 plot script
│   ├── L3_obstacle_scour/  # Tier 3: 2D obstacle scour & Fig. 4 plot script
│   ├── L4_offshore_caisson/# Tier 4: offshore caisson benchmarks & Figs. 5–7 plot script
│   └── sensitivity/        # Section 5: parametric sensitivity & Figs. 8–9 plot scripts
├── scripts/                # Header generation scripts (generate.py)
├── configure.ac            # GNU Autotools configuration script
├── Makefile.am             # Automake build definitions
├── COPYING                 # GNU General Public License v3
└── README.md               # Documentation and reference guide
```

---

## Authors & Development

- **Model Developer & Implementation**: **Xiaolong Song** (<xlsong@tju.edu.cn>), Tianjin University
- **Research Collaboration**: **Xiaolong Song**, **Zhong Xiao**

---

## Citation

If you use this model or code in your research, please cite:

```bibtex
@article{song_xiao_2026_xbeach_cohesive,
  author  = {Song, Xiaolong and Xiao, Zhong},
  title   = {Cohesive Soft Clay Scour Around Offshore Caissons Under Wave--Current Interaction Using Extended XBeach},
  journal = {Ocean Engineering},
  year    = {2026},
  note    = {In review}
}
```

---

## License

This software is released under the **GNU General Public License v3.0 (GPL-3.0)**, in accordance with the original XBeach open-source license. See [COPYING](COPYING) for details.
