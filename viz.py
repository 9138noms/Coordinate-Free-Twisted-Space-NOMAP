"""Visualize the result: go around a loop, come back changed.

Each twist does a specific thing to the frame you carry. We draw the START frame
(faint) and the END frame (bold) after one loop — a little 'compass' (heading =
solid red arrow) plus a 'left hand' (dashed blue arrow) so BOTH rotation and a
handedness flip are visible. Each panel's caption = what the blind probe
(probe.py) reads, knowing nothing but the local steps.

  py -3.12 viz.py   ->  D:/NOMS-LAB-D/NOMAP/outputs/holonomy.png
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

from builders import (flat_grid, cone, with_wormhole, mobius, mobius_loop,
                      wormhole_cycle)
from ruler import holonomy
from se2 import se2

OUT = r"D:\NOMS-LAB-D\NOMAP\outputs\holonomy.png"
HEAD, LEFT, GHOST = "#d62728", "#1f77b4", "#c2c2c2"
S = 0.85          # arrow length


def _arrow(ax, o, v, color, ls="-", lw=2.6, alpha=1.0):
    ax.add_patch(FancyArrowPatch((o[0], o[1]), (o[0] + v[0], o[1] + v[1]),
                 arrowstyle="-|>", mutation_scale=15, lw=lw, ls=ls,
                 color=color, alpha=alpha, shrinkA=0, shrinkB=0, zorder=4))


def _triad(ax, A, origin, ghost=False):
    ex, ey = A[:, 0] * S, A[:, 1] * S
    hc, lc = (GHOST, GHOST) if ghost else (HEAD, LEFT)
    _arrow(ax, origin, ex, hc, "-", 2.0 if ghost else 3.0)
    _arrow(ax, origin, ey, lc, "--", 2.0 if ghost else 3.0)


def _caption(ax, verdict, note):
    ax.text(0.5, 0.10, verdict, transform=ax.transAxes, ha="center", va="center",
            fontsize=9, color="#222", fontweight="bold")
    ax.text(0.5, 0.03, note, transform=ax.transAxes, ha="center", va="center",
            fontsize=8, color="#b51a1a")


def _loop_hint(ax, c=(0, 0), r=1.25):
    th = np.linspace(0, 2 * np.pi, 80)
    ax.plot(c[0] + r * np.cos(th), c[1] + r * np.sin(th), color="#e6e6e6", lw=1, zorder=0)


def panel_frame(ax, name, verdict, note, A, end=(0, 0), arc=None):
    ax.set_title(name, fontsize=12, fontweight="bold")
    _loop_hint(ax)
    _triad(ax, np.eye(2), (0, 0), ghost=True)          # before the loop
    if arc is not None:                                 # show a displacement glue
        ax.annotate("", xy=end, xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color="#9aa0a6", lw=1.6,
                                    connectionstyle=f"arc3,rad={arc}"))
    _triad(ax, A, end)                                  # after the loop
    _caption(ax, verdict, note)
    ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.7, 1.9)
    ax.set_aspect("equal"); ax.axis("off")


def panel_cover(ax):
    ax.set_title("cover (n=3)", fontsize=12, fontweight="bold")
    th = np.linspace(0, 2 * np.pi, 60)
    for k in range(3):
        y = -0.9 + k * 0.9
        ax.plot(0.55 * np.cos(th), y + 0.16 * np.sin(th), color="#cfcfcf", lw=1)
        ax.scatter([0.55], [y], color=HEAD, zorder=3, s=28)
        ax.text(0.78, y, f"sheet {k}", fontsize=8, va="center")
    ax.annotate("", xy=(0.55, 0.78), xytext=(0.55, -0.9),
                arrowprops=dict(arrowstyle="-|>", color=LEFT, lw=2.2,
                                connectionstyle="arc3,rad=-0.55"))
    ax.text(-1.15, 0.0, "1 loop\n= +1 sheet", fontsize=8.5, color=LEFT, va="center")
    _caption(ax, "MULTIVALUED / COVER, n=3", "frame returns identical — but you are NOT home")
    ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.7, 1.9)
    ax.set_aspect("equal"); ax.axis("off")


def panel_oneway(ax):
    ax.set_title("one-way (trapdoor)", fontsize=12, fontweight="bold")
    ax.scatter([-0.9, 0.9], [0.4, 0.4], color="#333", s=42, zorder=3)
    ax.text(-0.9, 0.66, "A", ha="center", fontsize=11)
    ax.text(0.9, 0.66, "B", ha="center", fontsize=11)
    ax.annotate("", xy=(0.75, 0.5), xytext=(-0.75, 0.5),
                arrowprops=dict(arrowstyle="-|>", color=HEAD, lw=3))
    ax.annotate("", xy=(-0.75, 0.28), xytext=(0.75, 0.28),
                arrowprops=dict(arrowstyle="-|>", color="#c2c2c2", lw=2.2, ls="--"))
    ax.plot([-0.12, 0.12], [0.18, 0.40], color="#b51a1a", lw=2.6)
    ax.plot([-0.12, 0.12], [0.40, 0.18], color="#b51a1a", lw=2.6)
    _caption(ax, "NON-RECIPROCAL / ONE-WAY", "round-trip is undefined, not zero")
    ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.7, 1.9)
    ax.set_aspect("equal"); ax.axis("off")


def main():
    fig, ax = plt.subplots(2, 3, figsize=(14, 10))

    Hf = holonomy(flat_grid(4), [(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)])
    panel_frame(ax[0, 0], "flat", "FLAT — no unreality",
                "end frame = start frame", Hf[:2, :2])

    sp, _, ring = cone(12, 0.6)
    panel_frame(ax[0, 1], "cone", "ROTATIONAL HOLONOMY, 0.60 rad",
                "same spot, compass turned 34.4 deg", holonomy(sp, ring)[:2, :2])

    panel_frame(ax[0, 2], "Mobius", "NON-ORIENTABLE, det = -1",
                "left hand FLIPPED — handedness reversed",
                holonomy(mobius(6), mobius_loop(6))[:2, :2])

    panel_frame(ax[1, 0], "wormhole", "TRANSLATIONAL HOLONOMY, 5.0",
                "same orientation, displaced (non-local glue)",
                np.eye(2), end=(1.15, 0.0), arc=-0.35)

    panel_cover(ax[1, 1])
    panel_oneway(ax[1, 2])

    fig.subplots_adjust(top=0.85, bottom=0.085, left=0.03, right=0.97,
                        hspace=0.42, wspace=0.12)
    fig.suptitle("NOMAP — go around a loop, come back changed",
                 fontsize=16, fontweight="bold", y=0.965)
    fig.text(0.5, 0.905, "coordinate-free: only the local steps are known; "
             "each caption is what a BLIND agent reads", ha="center",
             fontsize=10.5, color="#444")
    fig.text(0.5, 0.032, "solid red = heading (e_x)    dashed blue = left hand (e_y)    "
             "faint gray = frame BEFORE the loop", ha="center", fontsize=9.5, color="#555")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    fig.savefig(OUT, dpi=140)
    print("saved:", OUT)


if __name__ == "__main__":
    main()
