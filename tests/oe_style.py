"""
oe_style.py  —  Ocean Engineering (Elsevier) figure style helper
================================================================
Usage:
    from oe_style import apply_style, W1, W2, COLORS, savefig_pub

Call apply_style() once at module import; use W1 / W2 for figure widths.
"""

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import os

# ── Register Windows fonts if running in WSL ─────────────────────────────────
_win_font_dir = '/mnt/c/Windows/Fonts'
if os.path.isdir(_win_font_dir):
    for _f in ['times.ttf', 'timesbd.ttf', 'timesbi.ttf', 'timesi.ttf']:
        _p = os.path.join(_win_font_dir, _f)
        if os.path.isfile(_p):
            try:
                fm.fontManager.addfont(_p)
            except Exception:
                pass

# ── Column widths (inches) ────────────────────────────────────────────────────
W1 = 3.54   # single column  = 90 mm
W2 = 7.48   # full width     = 190 mm

# ── Color palette  (Tableau-10 color-blind-safe subset) ───────────────────────
COLORS = {
    'blue':   '#1f77b4',
    'red':    '#d62728',
    'green':  '#2ca02c',
    'orange': '#ff7f0e',
    'purple': '#9467bd',
    'brown':  '#8c564b',
    'grey':   '#7f7f7f',
}
C = list(COLORS.values())   # indexed shorthand: C[0]=blue, C[1]=red, C[2]=green


def apply_style():
    """Apply OE-compatible rcParams globally."""
    mpl.rcParams.update({
        # font
        'font.family':        'serif',
        'font.serif':         ['Times New Roman', 'DejaVu Serif'],
        'font.size':          8,
        'axes.titlesize':     8,
        'axes.labelsize':     8,
        'xtick.labelsize':    7,
        'ytick.labelsize':    7,
        'legend.fontsize':    7,
        # lines
        'lines.linewidth':    1.25,
        'lines.markersize':   4,
        # axes
        'axes.linewidth':     0.8,
        'axes.spines.top':    True,
        'axes.spines.right':  True,
        'xtick.direction':    'in',
        'ytick.direction':    'in',
        'xtick.major.width':  0.8,
        'ytick.major.width':  0.8,
        # legend
        'legend.frameon':     True,
        'legend.framealpha':  0.9,
        'legend.edgecolor':   '0.8',
        'legend.handlelength': 1.8,
        # figure
        'figure.dpi':         150,   # screen preview; override at save
        'savefig.dpi':        600,
        'savefig.bbox':       'tight',
        'savefig.pad_inches': 0.05,
        # math text
        'mathtext.fontset':   'stix',   # matches Times New Roman visually
    })


def label_panel(ax, letter, x=-0.12, y=1.06, **kwargs):
    """Add bold panel label '(a)' outside top-left of axes."""
    kw = dict(transform=ax.transAxes, fontsize=8, fontweight='bold',
              va='bottom', ha='left')
    kw.update(kwargs)
    ax.text(x, y, f'({letter})', **kw)


def savefig_pub(fig, path, dpi=600):
    """Save at publication DPI with tight layout."""
    fig.savefig(path, dpi=dpi, bbox_inches='tight', pad_inches=0.05)
    print(f'Saved: {path}')
