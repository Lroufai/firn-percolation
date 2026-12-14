"""
02_figure.py
============
Figure of experiment 01: water content profiles at the end of the melt (day 10) in the three firn columns, Richards
equation against the gravity-only scheme, and the cumulative outflow at 3 m depth.

Input: results/01_layered_firn.npz. Output: figures/01_layered_firn.png (and .svg)
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
DZ = 0.01
NAMES = ["A. Homogeneous firn", "B. Fine over coarse firn", "C. Ice layer at 1.2 m"]
INK, MUTED, GRID = "#26221d", "#6f675d", "#ddd2bf"
RICH, GRAV = "#7a3e22", "#4f7a8a"          # Richards: rust; gravity-only: slate blue
COL_COLORS = ["#7a3e22", "#c58b3b", "#4f7a8a"]
SHORT = {"A. Homogeneous firn": "A: homogeneous", "B. Fine over coarse firn": "B: fine over coarse",
         "C. Ice layer at 1.2 m": "C: ice layer"}

# optional: a folder of .ttf files (e.g. Source Sans 3) to match a document's typeface; DejaVu Sans otherwise
import os
from matplotlib import font_manager
if os.environ.get("FIG_FONT_DIR"):
    for f in Path(os.environ["FIG_FONT_DIR"]).glob("*.ttf"):
        font_manager.fontManager.addfont(str(f))
plt.rcParams.update({"font.family": [os.environ.get("FIG_FONT", "DejaVu Sans"), "DejaVu Sans"], "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlecolor": INK, "legend.frameon": False})


def main():
    d = np.load(ROOT / "results" / "01_layered_firn.npz")
    fig, axes = plt.subplots(1, 4, figsize=(7.4, 2.45), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.35]))
    for ax, name, letter in zip(axes[:3], NAMES, "abc"):
        for model, c, ls, lab in (("richards", RICH, "-", "Richards"), ("gravity", GRAV, "--", "Gravity only")):
            t = d[f"{name}|{model}|t"] / 86400
            th = d[f"{name}|{model}|theta"]
            i = int(np.argmin(abs(t - 10)))
            z = (np.arange(th.shape[1]) + 0.5) * DZ
            ax.plot(th[i], z, color=c, ls=ls, lw=1.4, label=lab)
        if name.startswith("B"):
            ax.axhline(1.2, color=MUTED, lw=0.6, ls=":")
            ax.text(0.47, 1.27, "fine above,\ncoarse below", ha="right", va="top", color=MUTED, fontsize=6.5)
        if name.startswith("C"):
            ax.axhspan(1.2, 1.3, color=GRID, lw=0)
            ax.text(0.47, 1.36, "ice layer", ha="right", va="top", color=MUTED, fontsize=6.5)
        ax.set_ylim(3, 0)
        ax.set_xlim(0, 0.48)
        ax.set_xticks([0, 0.2, 0.4])
        ax.set_title(f"({letter}) {SHORT[name]}", loc="left")
        ax.set_xlabel("Water content (m³/m³)")
        ax.grid(axis="x", color=GRID, lw=0.5)
    axes[0].set_ylabel("Depth (m)")
    axes[0].legend(loc="center right", fontsize=7, handlelength=2.2)
    ax = axes[3]
    for name, c in zip(NAMES, COL_COLORS):
        for model, ls in (("richards", "-"), ("gravity", "--")):
            t = d[f"{name}|{model}|t"] / 86400
            q = d[f"{name}|{model}|q"]
            cum = np.concatenate([[0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(t * 86400))]) * 1e3
            ax.plot(t, cum, color=c, ls=ls, lw=1.4)
            if model == "richards" or name.startswith("C"):
                ax.text(20.4, cum[-1], name[0], color=INK, fontsize=7, va="center", ha="left")
    ax.axvline(10, color=MUTED, lw=0.6, ls=":")
    ax.text(10.5, 40, "melt stops", color=MUTED, fontsize=7.5, ha="left", va="bottom", rotation=90)
    ax.set_xlim(0, 20)
    ax.set_title("(d) Outflow at 3 m", loc="left")
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Cumulative outflow (mm)")
    ax.grid(color=GRID, lw=0.5)
    fig.tight_layout(w_pad=0.8)
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / "figures" / "01_layered_firn.png", dpi=300)
    fig.savefig(ROOT / "figures" / "01_layered_firn.svg")


if __name__ == "__main__":
    main()
