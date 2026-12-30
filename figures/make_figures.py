#!/usr/bin/env python3
"""Generate publication figures for tilted-dirac-2d-lifshitz-limit-counting-operator.

Produces:
  - figures/fig1_dispersion_and_lifshitz_convergence.pdf
  - figures/fig2_unit_square_bracketing_and_counting.pdf
"""
import math
from math import factorial
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp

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


def make_ky_grid():
    edges = [0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 1.0, 4.0, 12.0]
    gl_x, gl_w = np.polynomial.legendre.leggauss(10)
    pts, wts = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        pts.append(0.5 * (lo + hi) + 0.5 * (hi - lo) * gl_x)
        wts.append(0.5 * (hi - lo) * gl_w)
    p = np.concatenate(pts)
    w = np.concatenate(wts)
    return np.concatenate((-p[::-1], p)), np.concatenate((w[::-1], w))


def hermite_fourier_factors(M, nodes, weights, ks):
    H = np.zeros((M, len(nodes)))
    H[0] = 1.0
    if M > 1:
        H[1] = 2.0 * nodes
    for a in range(1, M - 1):
        H[a + 1] = 2.0 * nodes * H[a] - 2.0 * a * H[a - 1]
    norms = np.array([(math.pi ** 0.25) * math.sqrt((2.0 ** a) * factorial(a)) for a in range(M)])
    W_H = (H / norms[:, None]) * weights[None, :]
    return W_H @ np.exp(-1j * np.outer(nodes, ks))


def k0_array_mp(vals):
    mp.mp.dps = 25
    return np.array([float(mp.besselk(0, float(v))) for v in vals], dtype=np.float64)


def tz_midpoint_eigs(W_func, a, b, z=1.0, D=1.0, N=350, top_k=6):
    eg = float(mp.euler)
    h = (b - a) / N
    xs = a + (np.arange(N) + 0.5) * h
    m = math.sqrt(2.0 * D * z)
    dists = np.arange(1, N, dtype=np.float64) * h
    k0_d = (D / math.pi) * k0_array_mp(m * dists) * h
    diag_val = (D / math.pi) * h * (math.log(4.0 / (m * h)) + 1.0 - eg)
    row0 = np.empty(N, dtype=np.float64)
    row0[0] = diag_val
    row0[1:] = k0_d
    idx = np.arange(N)
    K = row0[np.abs(idx[:, None] - idx[None, :])]
    W = W_func(xs)
    sqW = np.sqrt(W)
    T = (sqW[:, None] * K) * sqW[None, :]
    return np.sort(np.linalg.eigvalsh(T))[::-1][:top_k]


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1), constrained_layout=True)

    # Panel (a): Tilted Dirac dispersion slices E_+(k_x, 0) = t*k_x + sqrt(k_x^2 + 1)
    kx = np.linspace(-5.5, 2.5, 500)
    tilts = [(0.0, "#1f77b4", r"$t = 0$ ($s = 1$)"),
             (0.6, "#2ca02c", r"$t = 0.6$ ($s = 0.8$)"),
             (0.88, "#d95f02", r"$t = 0.88$ ($s \approx 0.475$)"),
             (0.96, "#7570b3", r"$t = 0.96$ ($s = 0.28$)")]
    for t, col, lbl in tilts:
        s = math.sqrt(1.0 - t * t)
        ep = t * kx + np.sqrt(kx ** 2 + 1.0)
        em = t * kx - np.sqrt(kx ** 2 + 1.0)
        ax1.plot(kx, ep, color=col, lw=1.8, label=lbl)
        ax1.plot(kx, em, color=col, lw=1.1, ls="--", alpha=0.65)
        kx_star = -t / s
        if kx_star >= -5.5:
            ax1.plot(kx_star, s, "o", color=col, ms=5.5, zorder=5)
    # Type-II critical line t = 1
    ax1.plot(kx, kx + np.sqrt(kx ** 2 + 1.0), color="#333333", lw=1.3, ls=":", label=r"$t = 1$ (Type-II limit)")
    ax1.axhline(0.0, color="#888888", lw=0.8, ls="-")
    ax1.set_xlim(-5.5, 2.5)
    ax1.set_ylim(-3.0, 4.0)
    ax1.set_xlabel(r"Longitudinal momentum $k_x$ ($k_y = 0$, $D = 1$)")
    ax1.set_ylabel(r"Energy $E_\pm(k_x, 0)$")
    ax1.set_title("(a) Escaping band minimum and collapsing gap")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel (b): Convergence of s^2 * mu_j(K_E) to lambda_j(T_1) for Gaussian U = exp(-r^2)
    s_vals = np.array([0.40, 0.20, 0.10, 0.05, 0.02, 0.01, 0.005])
    # Exact verified values from verify.py (Gaussian U=exp(-r^2), D=1, z=1)
    mu1 = np.array([0.565154, 0.678694, 0.755269, 0.802317, 0.834703, 0.846375, 0.852399])
    mu2 = np.array([0.301900, 0.360359, 0.402795, 0.432304, 0.455409, 0.464489, 0.469354])
    mu3 = np.array([0.168548, 0.214354, 0.252999, 0.280679, 0.302147, 0.310419, 0.314796])
    tz = tz_midpoint_eigs(lambda x: math.sqrt(math.pi) * np.exp(-x ** 2), -5.0, 5.0, z=1.0, D=1.0, N=360, top_k=3)

    ax2.plot(s_vals, mu1, "o-", color="#1b9e77", lw=1.8, ms=5, label=r"$s^2 \mu_1(K_E)$")
    ax2.plot(s_vals, mu2, "s-", color="#d95f02", lw=1.8, ms=5, label=r"$s^2 \mu_2(K_E)$")
    ax2.plot(s_vals, mu3, "^-", color="#7570b3", lw=1.8, ms=5, label=r"$s^2 \mu_3(K_E)$")
    for val, col, j in [(tz[0], "#1b9e77", 1), (tz[1], "#d95f02", 2), (tz[2], "#7570b3", 3)]:
        ax2.axhline(val, color=col, ls="--", lw=1.2, alpha=0.85)
        ax2.text(0.415, val + 0.012, rf"$\lambda_{j}(T_1) = {val:.3f}$", va="bottom", ha="left", fontsize=8.5, color=col)
    ax2.set_xlim(-0.01, 0.56)
    ax2.set_ylim(0.12, 0.94)
    ax2.set_xlabel(r"Gap-collapse parameter $s = \sqrt{1 - t^2}$")
    ax2.set_ylabel(r"Scaled Birman-Schwinger eigenvalues $s^2 \mu_j(K_E)$")
    ax2.set_title(r"(b) Norm convergence to $T_1$ for $U(x,y) = e^{-x^2-y^2}$")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.9)

    out = HERE / "fig1_dispersion_and_lifshitz_convergence.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1), constrained_layout=True)

    # Panel (a): Unit-square Dirichlet/Neumann bracketing at z = 1 across j = 1..6
    js = np.arange(1, 7)
    evs_1 = tz_midpoint_eigs(lambda x: np.ones_like(x), 0.0, 1.0, z=1.0, D=1.0, N=400, top_k=6)
    lb_1 = np.array([1.0 / math.sqrt((j * math.pi) ** 2 + 2.0) for j in js])
    ub_1 = np.array([1.0 / math.sqrt(((j - 1) * math.pi) ** 2 + 2.0) for j in js])

    for idx, j in enumerate(js):
        ax1.plot([j, j], [lb_1[idx], ub_1[idx]], color="#4c72b0", lw=2.4, zorder=3)
    ax1.plot(js, lb_1, "v", color="#4c72b0", ms=6, label=r"Dirichlet lower $((j\pi)^2 + 2)^{-1/2}$")
    ax1.plot(js, ub_1, "^", color="#4c72b0", ms=6, label=r"Neumann upper $(((j-1)\pi)^2 + 2)^{-1/2}$")
    ax1.plot(js, evs_1, "o", color="#d95f02", ms=6.5, zorder=5, label=r"$\lambda_j(T_1)$ (unit square)")
    ax1.axhline(1.0 / 7.0, color="#c44e52", ls="--", lw=1.4, label=r"Threshold $1/g = 1/7$")
    ax1.text(4.6, 1.0 / 7.0 + 0.02, r"$1/7 \approx 0.143$", color="#c44e52", fontsize=8.8)
    ax1.set_xticks(js)
    ax1.set_xlim(0.5, 6.5)
    ax1.set_ylim(0.0, 0.78)
    ax1.set_xlabel(r"Eigenvalue index $j$")
    ax1.set_ylabel(r"Eigenvalue $\lambda_j(T_1)$")
    ax1.set_title(r"(a) Unit-square bracketing at $z = 1$ ($g = 7$)")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel (b): Unit-square g = 2 regime across z in [1e-4, 1.0]
    zs = np.geomspace(1e-4, 1.0, 18)
    l1_vals, l2_vals = [], []
    for z in zs:
        ev = tz_midpoint_eigs(lambda x: np.ones_like(x), 0.0, 1.0, z=float(z), D=1.0, N=260, top_k=2)
        l1_vals.append(ev[0])
        l2_vals.append(ev[1])
    l1_vals = np.array(l1_vals)
    l2_vals = np.array(l2_vals)

    ax2.semilogx(zs, l1_vals, "o-", color="#1b9e77", lw=1.8, ms=4.5, label=r"$\lambda_1(T_z)$")
    ax2.semilogx(zs, l2_vals, "s-", color="#7570b3", lw=1.8, ms=4.5, label=r"$\lambda_2(T_z)$")
    ax2.axhline(0.5, color="#c44e52", ls="--", lw=1.5, label=r"Coupling inverse $1/g = 1/2$")
    ax2.axhline(1.0 / math.pi, color="#555555", ls=":", lw=1.4, label=r"Uniform cap $1/\pi \approx 0.3183$")
    ax2.fill_between(zs, 0.0, 1.0 / math.pi, color="#7570b3", alpha=0.12)
    ax2.set_xlim(1e-4, 1.0)
    ax2.set_ylim(0.0, 1.85)
    ax2.set_xlabel(r"Scaled binding energy $z = (s - E)/s^3$")
    ax2.set_ylabel(r"Counting-operator eigenvalues $\lambda_j(T_z)$")
    ax2.set_title(r"(b) Single-state separation at $g = 2$ ($\lambda_2 \leq 1/\pi < 1/2$)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.9)

    out = HERE / "fig2_unit_square_bracketing_and_counting.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
