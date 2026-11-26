"""
plot_L4_figures.py -- Publication figures for the Level-4 caisson-scour benchmark
================================================================================
Generates, from the final Level-4 NetCDF outputs:

  Fig5_L4_foundation_scour.png          L4a tide-only 4-panel characterisation
  Fig6_L4ab_wave_current_comparison.png L4a vs L4b wave-current, 3 panels
  Fig7_P1_old_vs_new_comparison.png     non-cohesive vs cohesive (tide) vs
                                        cohesive (wave+current), 4 panels

Geometry
--------
The emerged caisson occupies the dry footprint x in [90, 110] m and
y in [15, 25] m.  Cells inside this footprint carry no water, so bed shear
stress and bed change are identically zero there.  All diagnostic probes are
therefore placed on the wet rows immediately flanking the footprint (y = 14 m
for the south flank, y = 26 m for the north flank), where the corner scour
maxima occur.  Cross-section profiles are drawn along the south flank row
y = 14 m, which passes through both corner scour pits.

Time axis
---------
NetCDF `globaltime` is MORPHOLOGICAL time in seconds: the writer stores
`par%t * morfac` (ncoutput.F90), and with the default `morfacopt = 1` the
input horizon (tstop = 21600 s, morfac = 200) is divided by morfac on read,
so the hydrodynamic window is 108 s and the output horizon spans 0-21600 s
morphological = one half M2 tidal cycle (0-6 h). Bed change accumulates over
the accelerated horizon; hydrodynamic variables sample the 108 s window.
Figure axes therefore label time as morphological time.

Every plotted value is read from the NetCDF output; nothing is hard-coded.
Style: Ocean Engineering (Elsevier) through oe_style.py at 600 dpi.

Author: XBeach Research Team
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import netCDF4 as nc
import numpy as np
from matplotlib.ticker import MultipleLocator

from oe_style import apply_style, W2, C, label_panel, savefig_pub

apply_style()

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "..", "figures")
os.makedirs(FIG_DIR, exist_ok=True)

L4A_NC = os.path.join(BASE_DIR, "L4a_tide", "xboutput.nc")
L4B_NC = os.path.join(BASE_DIR, "L4b_wave", "xboutput.nc")
L4NC_NC = os.path.join(BASE_DIR, "L4_noncohesive", "xboutput.nc")

X_CAISSON = (90.0, 110.0)
Y_CAISSON = (15.0, 25.0)
TAU_CE = 0.30

# Wet-flank probe coordinates (outside the dry footprint).
PROBE_UP = (89.0, 14.0)     # upstream south corner
PROBE_DN = (111.0, 14.0)    # downstream south corner (L4b scour maximum)
PROBE_FLANK = (100.0, 13.0)  # lateral south flank
PROBE_WAKE = (115.0, 20.0)   # leeward wake (wet, beyond x = 110)
Y_ROW = 14.0                 # south-flank cross-section row


def load_dataset(path):
    ds = nc.Dataset(path)
    try:
        x = np.asarray(ds.variables["globalx"][0, :], dtype=float)
        y = np.asarray(ds.variables["globaly"][:, 0], dtype=float)
        t = np.asarray(ds.variables["globaltime"][:], dtype=float)
        zb = np.asarray(ds.variables["zb"][:], dtype=float)
        taubx = np.asarray(ds.variables["taubx"][:], dtype=float)
        if "tauby" in ds.variables:
            tauby = np.asarray(ds.variables["tauby"][:], dtype=float)
            taub = np.hypot(taubx, tauby)
        else:
            taub = np.abs(taubx)
    finally:
        ds.close()
    return {"x": x, "y": y, "t": t, "zb": zb, "taub": taub}


def idx(axis, target):
    return int(np.argmin(np.abs(axis - target)))


def caisson_patch():
    return mpatches.Rectangle(
        (X_CAISSON[0], Y_CAISSON[0]),
        X_CAISSON[1] - X_CAISSON[0], Y_CAISSON[1] - Y_CAISSON[0],
        lw=1.0, edgecolor="#222222", facecolor="#888888", alpha=0.85,
        hatch="///", zorder=5,
    )


d_l4a = load_dataset(L4A_NC)
d_l4b = load_dataset(L4B_NC)
d_l4nc = load_dataset(L4NC_NC)
print("Loaded all 3 datasets.")


# ------------------------------------------------------------------------------
def plot_fig5():
    out_path = os.path.join(FIG_DIR, "Fig5_L4_foundation_scour.png")
    fig, axes = plt.subplots(2, 2, figsize=(W2, 5.2))
    plt.subplots_adjust(wspace=0.30, hspace=0.40)

    x, y, t, zb, taub = (d_l4a[k] for k in ("x", "y", "t", "zb", "taub"))
    t_hr = t / 3600.0
    dz = (zb[-1] - zb[0]) * 1000.0
    tau_peak = taub.max(axis=0)

    # (a) final bed-level change (erosion negative, 0 = white)
    ax = axes[0, 0]
    label_panel(ax, "a")
    im = ax.pcolormesh(x, y, dz, cmap="RdBu_r", vmin=-0.30, vmax=0.30, shading="auto")
    ax.add_patch(caisson_patch())
    plt.colorbar(im, ax=ax, pad=0.03, aspect=20).set_label(r"$\Delta z_{\mathrm{b}}$ [mm]")
    ax.set_xlim(60, 140); ax.set_ylim(5, 35)
    ax.set_xlabel("$x$ [m]"); ax.set_ylabel("$y$ [m]")
    ax.xaxis.set_major_locator(MultipleLocator(20)); ax.yaxis.set_major_locator(MultipleLocator(10))

    # (b) peak bed shear stress
    ax = axes[0, 1]
    label_panel(ax, "b")
    im = ax.pcolormesh(x, y, tau_peak, cmap="YlOrRd", vmin=0.0, vmax=0.70, shading="auto")
    ax.add_patch(caisson_patch())
    cs = ax.contour(x, y, tau_peak, levels=[TAU_CE], colors="#000080",
                    linewidths=[1.0], linestyles=["--"], zorder=6)
    plt.colorbar(im, ax=ax, pad=0.03, aspect=20).set_label(r"$\tau_{\mathrm{b,max}}$ [Pa]")
    ax.set_xlim(60, 140); ax.set_ylim(5, 35)
    ax.set_xlabel("$x$ [m]"); ax.set_ylabel("$y$ [m]")
    ax.xaxis.set_major_locator(MultipleLocator(20)); ax.yaxis.set_major_locator(MultipleLocator(10))
    h, _ = cs.legend_elements()
    ax.legend([h[0]], [r"$\tau_{\mathrm{ce}} = 0.30$ Pa"], loc="lower left", fontsize=6.5)

    # (c) scour time series at wet-flank probes
    ax = axes[1, 0]
    label_panel(ax, "c")
    probes = [
        ("Upstream corner (89, 14) m", PROBE_UP, C[1], "-"),
        ("Downstream corner (111, 14) m", PROBE_DN, C[3], "--"),
        ("Lateral flank (100, 13) m", PROBE_FLANK, C[0], "-."),
        ("Leeward wake (115, 20) m", PROBE_WAKE, C[2], ":"),
    ]
    for plabel, (px, py), pcol, pls in probes:
        ii, jj = idx(x, px), idx(y, py)
        ax.plot(t_hr, (zb[:, jj, ii] - zb[0, jj, ii]) * 1000.0,
                label=plabel, color=pcol, ls=pls, lw=1.2)
    ax.axhline(0, color="gray", lw=0.6, ls=":")
    ax.set_xlabel("Morphological time [hr]"); ax.set_ylabel(r"$\Delta z_{\mathrm{b}}$ [mm]")
    ax.set_xlim(0, 6); ax.set_ylim(-0.35, 0.05)
    ax.legend(loc="lower left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_major_locator(MultipleLocator(0.1))

    # (d) bed shear stress time series
    ax = axes[1, 1]
    label_panel(ax, "d")
    for plabel, (px, py), pcol, pls in [
        ("Upstream corner (89, 14) m", PROBE_UP, C[1], "-"),
        ("Downstream corner (111, 14) m", PROBE_DN, C[3], "--"),
    ]:
        ii, jj = idx(x, px), idx(y, py)
        ax.plot(t_hr, taub[:, jj, ii], color=pcol, lw=1.2, ls=pls, label=plabel)
    ax.plot(t_hr, taub.mean(axis=(1, 2)), color=C[0], lw=1.2, ls="-.", label="Domain mean")
    ax.axhline(TAU_CE, color="#000080", ls=":", lw=1.0, label=r"$\tau_{\mathrm{ce}} = 0.30$ Pa")
    ax.set_xlabel("Morphological time [hr]"); ax.set_ylabel(r"$\tau_{\mathrm{b}}$ [Pa]")
    ax.set_xlim(0, 6); ax.set_ylim(0, 0.75)
    ax.legend(loc="upper left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_major_locator(MultipleLocator(0.2))

    savefig_pub(fig, out_path)
    plt.close(fig)


# ------------------------------------------------------------------------------
def plot_fig6():
    out_path = os.path.join(FIG_DIR, "Fig6_L4ab_wave_current_comparison.png")
    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.5))
    plt.subplots_adjust(wspace=0.34, bottom=0.22, top=0.88)

    x = d_l4a["x"]
    jrow = idx(d_l4a["y"], Y_ROW)
    ii_dn = idx(x, PROBE_DN[0])
    t_hr = d_l4a["t"] / 3600.0

    # (a) tau time series at downstream corner (scour maximum)
    ax = axes[0]
    label_panel(ax, "a")
    ax.plot(t_hr, d_l4a["taub"][:, jrow, ii_dn], color=C[0], ls="-", lw=1.2,
            label="Tide-only")
    ax.plot(t_hr, d_l4b["taub"][:, jrow, ii_dn], color=C[1], ls="--", lw=1.2,
            label="Wave–current")
    ax.axhline(TAU_CE, color="gray", ls=":", lw=0.8, label=r"$\tau_{\mathrm{ce}}=0.30$ Pa")
    ax.set_xlabel("Morphological time [hr]"); ax.set_ylabel(r"$\tau_{\mathrm{b}}$ [Pa]")
    ax.set_xlim(0, 6); ax.set_ylim(0, 2.2)
    ax.legend(loc="upper left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (b) tau along south-flank row y=14 m at final time
    ax = axes[1]
    label_panel(ax, "b")
    ax.plot(x, d_l4a["taub"][-1, jrow, :], color=C[0], ls="-", lw=1.2, label="Tide-only")
    ax.plot(x, d_l4b["taub"][-1, jrow, :], color=C[1], ls="--", lw=1.2, label="Wave–current")
    ax.axhline(TAU_CE, color="gray", ls=":", lw=0.8, label=r"$\tau_{\mathrm{ce}}=0.30$ Pa")
    ax.axvspan(*X_CAISSON, color="#888888", alpha=0.20, hatch="///")
    ax.set_xlabel("$x$ [m]"); ax.set_ylabel(r"$\tau_{\mathrm{b}}$ [Pa]")
    ax.set_xlim(70, 130); ax.set_ylim(0, 2.2)
    ax.legend(loc="upper left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(15)); ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (c) bed change along south-flank row y=14 m (through both corner pits)
    ax = axes[2]
    label_panel(ax, "c")
    ax.plot(x, (d_l4a["zb"][-1, jrow, :] - d_l4a["zb"][0, jrow, :]) * 1000.0,
            color=C[0], ls="-", lw=1.2, label="Tide-only")
    ax.plot(x, (d_l4b["zb"][-1, jrow, :] - d_l4b["zb"][0, jrow, :]) * 1000.0,
            color=C[1], ls="--", lw=1.2, label="Wave–current")
    ax.axhline(0, color="gray", ls=":", lw=0.6)
    ax.axvspan(*X_CAISSON, color="#888888", alpha=0.20, hatch="///")
    ax.set_xlabel("$x$ [m]"); ax.set_ylabel(r"$\Delta z_{\mathrm{b}}$ [mm]")
    ax.set_xlim(70, 130); ax.set_ylim(-2.6, 0.3)
    ax.legend(loc="lower left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(15)); ax.yaxis.set_major_locator(MultipleLocator(0.5))

    savefig_pub(fig, out_path)
    plt.close(fig)


# ------------------------------------------------------------------------------
def plot_fig7():
    out_path = os.path.join(FIG_DIR, "Fig7_P1_old_vs_new_comparison.png")
    fig, axes = plt.subplots(2, 2, figsize=(W2, 4.8))
    plt.subplots_adjust(wspace=0.30, hspace=0.40)

    x = d_l4a["x"]
    jrow = idx(d_l4a["y"], Y_ROW)
    ii_dn = idx(x, PROBE_DN[0])
    t_hr = d_l4a["t"] / 3600.0

    cases = [
        ("Non-cohesive (tide)", d_l4nc, C[2], "-"),
        ("Cohesive, tide-only", d_l4a, C[0], ":"),
        ("Cohesive, wave–current", d_l4b, C[1], "--"),
    ]

    # (a) tau at downstream corner
    ax = axes[0, 0]
    label_panel(ax, "a")
    for clabel, cdata, ccol, cls in cases:
        ax.plot(t_hr, cdata["taub"][:, jrow, ii_dn], label=clabel, color=ccol, ls=cls, lw=1.3)
    ax.axhline(TAU_CE, color="gray", ls=":", lw=0.8, label=r"$\tau_{\mathrm{ce}}=0.30$ Pa")
    ax.set_xlabel("Morphological time [hr]"); ax.set_ylabel(r"$\tau_{\mathrm{b}}$ [Pa]")
    ax.set_xlim(0, 6); ax.set_ylim(0, 2.8)
    ax.legend(loc="upper left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (b) scour at downstream corner
    ax = axes[0, 1]
    label_panel(ax, "b")
    for clabel, cdata, ccol, cls in cases:
        ax.plot(t_hr, (cdata["zb"][:, jrow, ii_dn] - cdata["zb"][0, jrow, ii_dn]) * 1000.0,
                label=clabel, color=ccol, ls=cls, lw=1.3)
    ax.axhline(0, color="gray", ls=":", lw=0.6)
    ax.set_xlabel("Morphological time [hr]"); ax.set_ylabel(r"$\Delta z_{\mathrm{b}}$ [mm]")
    ax.set_xlim(0, 6); ax.set_ylim(-2.6, 0.3)
    ax.legend(loc="lower left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (c) final bed change along south-flank row y=14 m
    ax = axes[1, 0]
    label_panel(ax, "c")
    for clabel, cdata, ccol, cls in cases:
        ax.plot(x, (cdata["zb"][-1, jrow, :] - cdata["zb"][0, jrow, :]) * 1000.0,
                label=clabel, color=ccol, ls=cls, lw=1.3)
    ax.axhline(0, color="gray", ls=":", lw=0.6)
    ax.axvspan(*X_CAISSON, color="#888888", alpha=0.20, hatch="///")
    ax.set_xlabel("$x$ [m]"); ax.set_ylabel(r"$\Delta z_{\mathrm{b}}$ [mm]")
    ax.set_xlim(70, 130); ax.set_ylim(-2.6, 0.3)
    ax.legend(loc="lower left", fontsize=6.0)
    ax.xaxis.set_major_locator(MultipleLocator(15)); ax.yaxis.set_major_locator(MultipleLocator(0.5))

    # (d) summary bars (computed from fields)
    ax = axes[1, 1]
    label_panel(ax, "d")
    bar_labels = ["Non-cohesive\n(tide)", "Cohesive\n(tide-only)", "Cohesive\n(wave–current)"]
    # Restrict the bar statistics to the physical region (x >= 70 m), matching
    # check_L4.py and the GCI ledger: the x < 70 m wave-maker/relaxation zone is a
    # numerical boundary artefact and must not enter the headline comparison.
    max_scour, peak_taub = [], []
    for _, c, _, _ in cases:
        # `x` is staggered (nx+1 samples) and `zb` carries the same nx+1 columns,
        # so the mask spans the full staggered axis.
        x_all = np.asarray(c["x"], dtype=float)
        mask_phys = ~(x_all < 70.0)
        dzb = (c["zb"][-1] - c["zb"][0])[:, : x_all.size]
        taub = np.asarray(c["taub"])
        if taub.ndim == 3:
            # (time, j, i): the summary bar reports the peak over the whole run,
            # which is the quantity check_L4.py and Table 2 quote.
            taub = taub.max(axis=0)
        taub = taub[:, : x_all.size]
        dzb_phys = dzb[:, mask_phys]
        taub_phys = taub[:, mask_phys]
        max_scour.append(abs(float(dzb_phys.min())) * 1000.0)
        peak_taub.append(float(np.max(taub_phys)))

    xi = np.arange(len(bar_labels))
    bw = 0.35
    r1 = ax.bar(xi - bw / 2, max_scour, bw, label="Max scour depth [mm]",
                color="#337ab7", edgecolor="k", lw=0.6)
    ax2 = ax.twinx()
    r2 = ax2.bar(xi + bw / 2, peak_taub, bw, label=r"Peak $\tau_{\mathrm{b}}$ [Pa]",
                 color="#f0ad4e", edgecolor="k", lw=0.6)
    ax.set_ylabel("Scour depth [mm]", color="#337ab7")
    ax2.set_ylabel(r"Peak $\tau_{\mathrm{b}}$ [Pa]", color="#b37400")
    ax.tick_params(axis="y", labelcolor="#337ab7")
    ax2.tick_params(axis="y", labelcolor="#b37400")
    ax.set_xticks(xi); ax.set_xticklabels(bar_labels)
    ax.set_ylim(0, max(max_scour) * 1.35)
    ax2.set_ylim(0, max(peak_taub) * 1.35)
    for rect in r1:
        ax.text(rect.get_x() + rect.get_width() / 2, rect.get_height(),
                f"{rect.get_height():.2f}", ha="center", va="bottom",
                fontsize=6.5, color="#1e5799", fontweight="bold")
    for rect in r2:
        ax2.text(rect.get_x() + rect.get_width() / 2, rect.get_height(),
                 f"{rect.get_height():.2f}", ha="center", va="bottom",
                 fontsize=6.5, color="#b37400", fontweight="bold")

    savefig_pub(fig, out_path)
    plt.close(fig)


if __name__ == "__main__":
    print("Generating Fig. 5..."); plot_fig5()
    print("Generating Fig. 6..."); plot_fig6()
    print("Generating Fig. 7..."); plot_fig7()
    print("All 3 figures generated.")
