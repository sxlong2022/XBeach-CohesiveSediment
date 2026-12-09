# XBeach-CohesiveSediment

**An Open-Source Morphodynamic Extension of XBeach for Cohesive Soft Clay Scour Modeling**

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Fortran](https://img.shields.io/badge/Language-Fortran_90-orange.svg)](https://fortran-lang.org)
[![NetCDF](https://img.shields.io/badge/I%2FO-NetCDF-brightgreen.svg)](https://www.unidata.ucar.edu/software/netcdf/)

**Release v1.1.0** — source, tests, and ledgers synchronized with the published *Ocean Engineering* paper (DOI: [10.1016/j.oceaneng.2026.130015](https://doi.org/10.1016/j.oceaneng.2026.130015)).

---

## Overview

**XBeach-CohesiveSediment** is an open-source extension developed on the stable codebase of **XBeach v1.24 (Kingsday release / SVN revision 5583, Deltares)**, extending its capabilities from cohesionless sands to **deep marine soft clays and cohesive sediments**.

While standard XBeach (v1.24) relies on non-cohesive sediment transport formulations (Soulsby–van Rijn based on grain diameter $D_{50}$ and the Shields curve), this extension implements a fully coupled cohesive sediment constitutive framework into the depth-averaged shallow-water solver. This enables project-scale, storm-duration simulations of cohesive seabed morphodynamics and localized scour around marine infrastructure under combined tidal currents and phase-resolving non-hydrostatic waves.
This repository provides the complete modified source code, compilation scripts, and four-tier verification and benchmark evaluation hierarchy described in:

> **Song, X. and Xiao, Z. (2027).** *Cohesive soft clay scour around offshore caissons under wave–current interaction using extended XBeach*. *Ocean Engineering*, **376**, 130015. https://doi.org/10.1016/j.oceaneng.2026.130015
>
> **Publication status:** Published; assigned to Volume 376 (February 2027), Article 130015. The Crossref record was created on 7 December 2026.

---

## Key Model Features

1. **Partheniades (1965) Surface Erosion Law**: Parameterizes inter-particle electrochemical detachment governed by excess bed shear stress:
   $$E = M_{\mathrm{ero}} \left(\frac{\tau_{\mathrm{b}}}{\tau_{\mathrm{ce}}} - 1\right) \quad \text{for } \tau_{\mathrm{b}} > \tau_{\mathrm{ce}}$$

2. **Krone (1962) Floc Deposition Formulation**: Represents the probability of settling floc adhesion under decelerating slack-water flows:
   $$D = w_{\mathrm{s}} \, c_{\mathrm{b}} \left(1 - \frac{\tau_{\mathrm{b}}}{\tau_{\mathrm{cd}}}\right) \quad \text{for } \tau_{\mathrm{b}} < \tau_{\mathrm{cd}}$$

3. **Sanford & Maa (2001) Depth-Hardening Resistance**: Captures self-weight consolidation through an exponential increase in critical shear stress with scour depth, producing an asymptotic self-limiting scour regime:
   $$\tau_{\mathrm{ce}}(z) = \tau_{\mathrm{ce},0} \exp(\beta z_{\mathrm{scour}})$$

4. **Continuous Mass Erosion with Depth-Hardening Closure**: Activates accelerated bulk remobilization when storm-induced bed shear stress exceeds the macroscopic shear resistance of the consolidated clay matrix. The surface branch supplies the baseline term of the mass-erosion branch, so both branches join continuously at $\tau_{\mathrm{b}} = \tau_{\mathrm{mw}}$. Above the depth-hardening cap $z^{\ast}$ the local strength has already reached the mobilization threshold, so the surface term vanishes and erosion reduces to the pure mass-erosion rate. The piecewise law has three branches, listed in ascending bed shear stress:

   | Regime | Erosion rate $E$ |
   |---|---|
   | $\tau_{\mathrm{ce}} < \tau_{\mathrm{b}} < \tau_{\mathrm{mw}}$ | $M_{\mathrm{ero}} \left(\tau_{\mathrm{b}}/\tau_{\mathrm{ce}} - 1\right)$ |
   | $\tau_{\mathrm{b}} \ge \tau_{\mathrm{mw}}$, $z < z^{\ast}$ | $M_{\mathrm{ero}} \left(\tau_{\mathrm{mw}}/\tau_{\mathrm{ce}} - 1\right) + M_{\mathrm{mw}} \left(\tau_{\mathrm{b}} - \tau_{\mathrm{mw}}\right)/\tau_{\mathrm{mw}}$ |
   | $\tau_{\mathrm{b}} \ge \tau_{\mathrm{mw}}$, $z \ge z^{\ast}$ | $M_{\mathrm{mw}} \left(\tau_{\mathrm{b}} - \tau_{\mathrm{mw}}\right)/\tau_{\mathrm{mw}}$ |

   **Parameter monotonicity ordering.** The coefficients must satisfy
   $$\frac{M_{\mathrm{mw}}}{M_{\mathrm{ero}}} \ge \frac{\tau_{\mathrm{mw}}}{\tau_{\mathrm{ce}}}$$
   so the erosion rate is non-decreasing across $\tau_{\mathrm{mw}}$. This constraint keeps accelerated failure ordered with respect to the surface branch.

   **Hysteretic non-transport deadband.** The stress interval $\tau_{\mathrm{cd}} < \tau_{\mathrm{b}} < \tau_{\mathrm{ce}}$ forms a hysteretic non-transport deadband. Neither erosion nor deposition acts inside it, so the bed state depends on the loading path.

   **Asymptotic strength cap.** Because $\tau_{\mathrm{ce}}(z)$ hardens exponentially, bulk remobilization stops where local strength reaches the mobilization threshold:
   $$z^{\ast} = \frac{1}{\beta} \ln\left(\frac{\tau_{\mathrm{mw}}}{\tau_{\mathrm{ce},0}}\right)$$
   This cap bounds the depth of mass erosion. For $\beta = 0$ the strength profile is uniform, $z^{\ast} \to \infty$, and the middle branch applies over the whole erodible column.

5. **Integrated NetCDF Output**: Standardized global exports of cohesive erosion rate (`ero_coh`), deposition flux (`depo_coh`), and evolved bed strength (`tau_c_bed`) alongside hydrodynamics (`taubx`, `tauby`, `zs`) for downstream structural-geotechnical coupling.

---

## Cohesive Parameter Reference

Activate the cohesive module by setting `sedtype = 1` in `params.txt`. The following parameters are introduced:

| Parameter | Type | Default | Unit | Indicative Marine Clay Range | Description |
|---|---|---|---|---|---|
| `sedtype` | Integer | `0` | - | `1` | Sediment type: `0` = non-cohesive sand (standard XBeach); `1` = cohesive sediment |
| `tau_ce` | Real | required | Pa | $0.1\text{--}1.2$ | Critical erosion shear stress at initial bed surface $\tau_{\mathrm{ce},0}$; mandatory and must be $>0$ when `sedtype = 1` |
| `M_ero` | Real | required | kg/m²/s | $10^{-5}\text{--}10^{-3}$ | Surface erodibility rate coefficient; mandatory and must be $>0$ when `sedtype = 1` |
| `tau_cd` | Real | `0.5 * tau_ce` | Pa | $0.02\text{--}0.25$ | Critical deposition shear stress ($\tau_{\mathrm{cd}} < \tau_{\mathrm{ce}}$); assigned as half of `tau_ce` when omitted |
| `ws_mud` | Real | `5.0e-4` | m/s | $10^{-4}\text{--}5 \times 10^{-3}$ | Flocculated settling velocity in seawater |
| `beta_tc` | Real | `0.0` | m⁻¹ | $0.5\text{--}15.0$ | Bed-hardening rate parameter ($\beta = 0$ gives a uniform strength profile) |
| `tau_mw` | Real | `0.0` | Pa | $1.5\text{--}5.0$ | Critical mass-erosion shear stress threshold ($0$ = branch deactivated) |
| `M_mw` | Real | `M_ero` | kg/m²/s | $10^{-4}\text{--}10^{-2}$ | Mass-erosion rate coefficient; assigned as `M_ero` when omitted |

Omitting `tau_cd`, `ws_mud`, `tau_mw`, `M_mw`, or `beta_tc` leaves the sentinel `-123` in `params.def`; `initialize.F90` then applies the defaults above. `tau_ce` and `M_ero` have no fallback, and a `sedtype = 1` deck that omits either one halts with an explicit error. The solver also warns when a deck violates the monotonicity ordering $M_{\mathrm{mw}}/M_{\mathrm{ero}} \ge \tau_{\mathrm{mw}}/\tau_{\mathrm{ce}}$.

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
make
```

The build must run sequentially: the Fortran module graph (`mnemmodule`,
`iso_c_utils`, `logging_module`) is resolved by `make`'s dependency order, and a
parallel `make -j` can launch a consumer before its producer's `.mod` file
exists. The compiled binary is written to `src/xbeach/xbeach`.

Verify the build by running the binary in any prepared case directory; the
banner reports the model version, and a missing `params.txt` is the expected
response when the binary is started outside a case:
```bash
cd tests/L1_analytical && python3 make_L1.py
cd runs/L1 && ../../../src/xbeach/xbeach
```

---

## Verification and Benchmark Evaluation Hierarchy

Test cases implementing the four-tier verification and benchmark evaluation hierarchy are located in `tests/`:

### Level 1: Analytical Verification (`tests/L1_analytical/`)

Verifies arithmetic exactness against closed-form solutions for the surface branch, the mass-erosion branch below the depth-hardening cap, and the $z \ge z^{\ast}$ closure.

| Script | Purpose |
|---|---|
| `make_L1.py` / `check_L1.py` | Surface branch only ($\tau_{\mathrm{mw}} = 0$, hydrostatic column) |
| `make_L1b.py` / `check_L1b.py` | $z \ge z^{\ast}$ mass-erosion branch on a driven flume ($\tau_{\mathrm{b}} \approx 1.9$ Pa) |
| `make_L1_ABC.py` | Three sub-tests A/B/C isolating $\tau_{\mathrm{mw}} = 0$, `0.5` Pa, and `1000` Pa |
| `plot_L1.py` | Fig. 2 |

Every generator writes its inputs to a local `runs/` subdirectory and accepts `--workdir DIR` plus an optional `--xbeach PATH` runner, so the suite carries no machine-specific absolute path:

```bash
cd tests/L1_analytical
python3 make_L1.py     --xbeach ../../src/xbeach/xbeach
python3 check_L1.py
python3 make_L1b.py    --xbeach ../../src/xbeach/xbeach
python3 check_L1b.py
python3 make_L1_ABC.py --xbeach ../../src/xbeach/xbeach
```

`check_L1b.py` reports a relative error of $0.00\%$ against the $z \ge z^{\ast}$ closed form, and the A/B/C sub-tests match Eq. (6) to machine precision.

### Level 2: 1D Flume Hydro-Morphodynamic Consistency (`tests/L2_1D_flume/`)

Validates continuous hydrodynamic coupling, slope-driven shear stress, and suspended advection–deposition equilibrium. The deck exports `ccg`, `Susg`, and `Svsg` so the mass-budget audit can run.

```bash
cd tests/L2_1D_flume
python3 make_L2.py --xbeach ../../src/xbeach/xbeach
python3 check_L2.py
```

`check_L2.py` confirms that `ero_coh` matches $M_{\mathrm{ero}}(\tau_{\mathrm{b}}/\tau_{\mathrm{ce}} - 1)$ to machine precision when evaluated with the model's own $\tau_{\mathrm{b}}$, and that the bed lowers as expected.

### Level 3: 2D Obstacle Scour (`tests/L3_obstacle_scour/`)

Evaluates spatial flow contraction, obstacle-flank shear amplification, scour-pit development, and the non-erodible structural boundary.

```bash
cd tests/L3_obstacle_scour
python3 make_L3.py --xbeach ../../src/xbeach/xbeach
python3 check_L3.py
```

`check_L3.py` runs five independent checks. The reference run reports $\varepsilon_{\max} = 0.0000\%$ on the Partheniades formula and $V_{\mathrm{ero}} = 0.4181$ m$^3$.

### Level 4: Offshore Caisson Scour Benchmark (`tests/L4_offshore_caisson/`)

Demonstrates engineering-scale scour around an offshore gravity-base foundation under three regimes:

| Case | Forcing | Solver | $\Delta x$ | CFL |
|---|---|---|---|---|
| `L4a_tide` | Tidal current only | `wavemodel = surfbeat` | 1.0 m | 0.70 |
| `L4b_wave` | Collinear wave–current | `wavemodel = nonh` | 1.0 m | 0.35 |
| `L4_noncohesive` | Tidal current only | `wavemodel = surfbeat` | 1.0 m | 0.70 |

```bash
cd tests/L4_offshore_caisson
for c in L4a_tide L4b_wave L4_noncohesive; do (cd $c && ../../../src/xbeach/xbeach); done
python3 check_L4.py               # diagnostic ledger, all three cases
python3 check_mass_balance.py     # Eq. (10) budget across L2/L3/L4a/L4b
python3 plot_L4_figures.py        # Figs. 5-7
```

`check_L4.py` and `check_mass_balance.py` accept `--dir CASE=NCDIR` to audit a run held outside the repository.

#### Grid-convergence study

`make_grid_convergence.py` evaluates the observed order of accuracy, the Richardson limit, and the Grid Convergence Index of $V_{\mathrm{phys}}$. It synthesises the refinement levels on demand from the two baseline decks:

```bash
python3 make_grid_convergence.py --prepare          # write dx025/050/100 plus the CFL control
python3 make_grid_convergence.py --prepare --run    # write, solve, then analyse
python3 make_grid_convergence.py --csv gci_r2.csv --json gci_r2.json
```

`--prepare` reproduces the archived level decks byte for byte. The refined meshes inherit the baseline Courant number, and the temporal-control deck halves it at the coarsest spacing. The $\Delta x = 0.5$ m non-hydrostatic level is documented and excluded from the formal GCI because the wave maker is stability-limited at that resolution.

#### Shear-stress sensitivity study

`assemble_sensitivity.py` collects the response to threshold and roughness perturbations along two routes. Route A divides $\tau_{\mathrm{ce}}$, $\tau_{\mathrm{cd}}$, and $\tau_{\mathrm{mw}}$ by $k$; Route B multiplies $c_{\mathrm{f}}$ by $k$. Route A isolates the constitutive threshold response, and Route B embeds the full roughness–shear feedback.

```bash
python3 assemble_sensitivity.py --prepare          # write all 24 sweep decks
python3 assemble_sensitivity.py --prepare --run    # write, solve, then assemble
```

The $k = 1.00$ solution is shared between the two routes, so only 21 decks are solved. Outputs are `sensitivity_r2.csv` and `sensitivity_r2.json`.

### Full Paper Figure Reproduction (Figures 1–9)

In addition to automated numerical verification, the repository ships 600-dpi figure reproduction scripts that match the *Ocean Engineering* style module (`oe_style.py`):

- **Fig. 1**: Code architecture and morphodynamic feedback flowchart (`python3 tests/plot_Fig1_flowchart.py`)
- **Fig. 2**: L1 analytical unit-test verification curves (`python3 tests/L1_analytical/plot_L1.py`)
- **Fig. 3**: L2 1D flume consistency (`python3 tests/L2_1D_flume/plot_L2.py`)
- **Fig. 4**: L3 2D obstacle scour pit and transects (`python3 tests/L3_obstacle_scour/plot_L3.py`)
- **Figs. 5–7**: L4 caisson scour under tide and wave–current forcing (`python3 tests/L4_offshore_caisson/plot_L4_figures.py`)
- **Fig. 8**: Parametric sensitivity sweeps for $\beta$, $M_{\mathrm{ero}}$, and $\tau_{\mathrm{cd}}$ (`python3 tests/sensitivity/plot_Fig8_sensitivity.py`)
- **Fig. 9**: Buckingham $\Pi$ dimensionless scaling curves and the analytical equilibrium law, Eq. (11) (`python3 tests/sensitivity/plot_Fig9_dimensionless.py`)

All images are written to `tests/figures/`.

### Section 5: Constitutive Parameter Sweeps (`tests/sensitivity/`)

Three one-dimensional sweeps in the L2 flume geometry, each writing a summary CSV that Fig. 8 and Fig. 9 consume:

| Script | Fixed conditions | Swept parameter |
|---|---|---|
| `beta_sensitivity.py` | $\tau_{\mathrm{ce}} = 0.30$ Pa, $M_{\mathrm{ero}} = 3\times10^{-4}$ kg/m²/s, $\Delta z_{\mathrm{s}} = 0.06$ m, $t = 600$ s | $\beta = 0, 2, 5, 10$ m⁻¹ |
| `mero_sensitivity.py` | $\tau_{\mathrm{ce}} = 0.30$ Pa, $\beta = 5$ m⁻¹, $\Delta z_{\mathrm{s}} = 0.50$ m, $t = 1800$ s | $M_{\mathrm{ero}} = 3\times10^{-5}$–$10^{-3}$ kg/m²/s |
| `taucd_sensitivity.py` | $\tau_{\mathrm{ce}} = 0.30$ Pa, $M_{\mathrm{ero}} = 10^{-4}$ kg/m²/s, $\Delta z_{\mathrm{s}} = 0.50$ m, $t = 1800$ s | $\tau_{\mathrm{cd}} = 0.02$–$0.20$ Pa |

```bash
cd tests/sensitivity
python3 beta_sensitivity.py
python3 mero_sensitivity.py
python3 taucd_sensitivity.py
python3 plot_Fig8_sensitivity.py
python3 plot_Fig9_dimensionless.py
```

Each script accepts `--workdir DIR` and `--xbeach PATH`, and stops with a clear error when the executable is missing. Runs go to `tests/sensitivity/runs/`, and the shipped `*_summary.csv` files stay version-controlled as the reference ledger.

---

## Repository Structure

```
XBeach-CohesiveSediment/
├── src/
│   ├── xbeach/                      # Executable driver (xbeach.F90)
│   └── xbeachlibrary/               # Core numerical library
│       ├── params.def               # Cohesive scalar parameters
│       ├── variables.def            # Cohesive spatial fields (tau_c_bed, ero_coh, depo_coh)
│       ├── initialize.F90           # Startup validation and sed_init defaults
│       └── morphevolution.F90       # Strength hardening and cohesive flux (transus)
├── tests/
│   ├── oe_style.py                  # Publication figure style module
│   ├── plot_Fig1_flowchart.py       # Fig. 1
│   ├── figures/                     # Generated 600-dpi figures (git-ignored)
│   ├── L1_analytical/               # Tier 1: surface, mass-erosion, and z >= z* branches
│   │   ├── make_L1.py  check_L1.py
│   │   ├── make_L1b.py check_L1b.py
│   │   ├── make_L1_ABC.py
│   │   ├── plot_L1.py               # Fig. 2
│   │   └── test_partheniades.F90    # Standalone arithmetic reference
│   ├── L2_1D_flume/                 # Tier 2: hydrodynamic-morphodynamic coupling
│   │   ├── make_L2.py  check_L2.py  plot_L2.py   # Fig. 3
│   ├── L3_obstacle_scour/           # Tier 3: 2D obstacle scour
│   │   ├── make_L3.py  check_L3.py  plot_L3.py   # Fig. 4
│   ├── L4_offshore_caisson/         # Tier 4: caisson benchmarks, Figs. 5-7
│   │   ├── L4a_tide/                # params.txt tide.txt x.grd y.grd bed.dep ne.dep
│   │   ├── L4b_wave/                # same six input files
│   │   ├── L4_noncohesive/          # same six input files
│   │   ├── check_L4.py              # Diagnostic ledger (S_max, V_phys, perimeter)
│   │   ├── check_mass_balance.py    # Eq. (10) closure across all four tiers
│   │   ├── make_grid_convergence.py # GCI ledger + --prepare / --run generators
│   │   ├── assemble_sensitivity.py  # Route A/B sweep ledger + --prepare / --run
│   │   ├── plot_L4_figures.py       # Figs. 5-7
│   │   ├── gci_r2.csv  gci_r2.json              # shipped grid-convergence ledger
│   │   ├── mass_balance_r2.json                 # shipped Eq. (10) ledger
│   │   └── sensitivity_r2.csv  sensitivity_r2.json   # shipped sweep ledger
│   └── sensitivity/                 # Section 5 sweeps, Figs. 8-9
│       ├── beta_sensitivity.py      # bed-hardening rate
│       ├── mero_sensitivity.py      # surface erodibility
│       ├── taucd_sensitivity.py     # deposition threshold
│       ├── beta_tc_summary.csv  mero_summary.csv  taucd_summary.csv
│       ├── plot_Fig8_sensitivity.py         # Fig. 8
│       └── plot_Fig9_dimensionless.py       # Fig. 9, Eq. (11)
├── scripts/
│   └── generate.py                  # Generates params.F90, variables.F90, spacedecl.inc
├── configure.ac                     # GNU Autotools configuration
├── Makefile.am                      # Automake build definitions
├── COPYING                          # GNU General Public License v3
└── README.md
```

---

## Authors & Development

- **Model Developer & Implementation**: **Xiaolong Song** (<xlsong@tju.edu.cn>), Tianjin University
- **Research Collaboration**: **Xiaolong Song**, **Zhong Xiao**

---

## Citation

If you use this model or code in your research, please cite:

```bibtex
@article{song_xiao_2027_xbeach_cohesive,
  author  = {Song, Xiaolong and Xiao, Zhong},
  title   = {Cohesive soft clay scour around offshore caissons under wave--current interaction using extended XBeach},
  journal = {Ocean Engineering},
  year    = {2027},
  volume  = {376},
  pages   = {130015},
  doi     = {10.1016/j.oceaneng.2026.130015},
  url     = {https://doi.org/10.1016/j.oceaneng.2026.130015}
}
```

---

## License

This software is released under the **GNU General Public License v3.0 (GPL-3.0)**, in accordance with the original XBeach open-source license. See [COPYING](COPYING) for details.
