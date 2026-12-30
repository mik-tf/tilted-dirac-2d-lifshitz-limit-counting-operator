#!/usr/bin/env python3
"""Generate companion introduction figure for tilted-dirac-2d-lifshitz-limit-counting-operator."""
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 150,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def main():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0), constrained_layout=True)

    # Panel (a): Escaping valley k_x^*(t) and collapsing gap [-s, s]
    ts = np.linspace(0.0, 0.985, 300)
    ss = np.sqrt(1.0 - ts ** 2)
    kx_star = -ts / ss
    ax1.fill_between(ts, -ss, ss, color="#1b9e77", alpha=0.16, label=r"Spectral gap $(-s, s)$")
    ax1.plot(ts, ss, color="#1b9e77", lw=1.8, label=r"Upper edge $+s = \sqrt{1 - t^2}$")
    ax1.plot(ts, -ss, color="#1b9e77", lw=1.4, ls="--", label=r"Lower edge $-s$")
    ax1_r = ax1.twinx()
    ax1_r.spines["top"].set_visible(False)
    ax1_r.plot(ts, -kx_star, color="#d95f02", lw=1.8, label=r"Valley shift $|k_x^*| = t/s$")
    ax1.set_xlabel(r"Tilt parameter $t \in [0, 1)$")
    ax1.set_ylabel(r"Gap edges $\pm s$ ($D = 1$)", color="#1b9e77")
    ax1_r.set_ylabel(r"Momentum shift $|k_x^*|$", color="#d95f02")
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(-1.1, 1.1)
    ax1_r.set_ylim(0.0, 6.2)
    ax1.set_title("(a) Gap collapse and valley escape")
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="center left", bbox_to_anchor=(0.02, 0.50), frameon=True, framealpha=0.95, fontsize=7.8)

    # Panel (b): Scaling trajectory v = g s^2 and bound-state count in (-s, s) for unit square
    s_grid = np.linspace(0.0, 0.5, 200)
    ax2.plot(s_grid, 2.0 * s_grid ** 2, color="#1b9e77", lw=2.0, label=r"$v = 2 s^2$ (exact 1 state in $(-s, s)$)")
    ax2.plot(s_grid, 7.0 * s_grid ** 2, color="#d95f02", lw=2.0, ls="-.", label=r"$v = 7 s^2$ (2 to 3 states below $s - s^3$)")
    ax2.fill_between(s_grid, 0.0, 2.0 * s_grid ** 2, color="#1b9e77", alpha=0.10)
    ax2.set_xlim(0.0, 0.5)
    ax2.set_ylim(0.0, 1.8)
    ax2.set_xlabel(r"Gap-collapse parameter $s = \sqrt{1 - t^2}$")
    ax2.set_ylabel(r"Critical potential strength $v = g s^2$")
    ax2.set_title(r"(b) Critical parabolic Lifshitz curves $v = g s^2$")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92)

    out = HERE / "fig1_tilted_lifshitz_overview.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
