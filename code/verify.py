#!/usr/bin/env python3
"""Pure-Python verification suite for the 2D massive tilted Dirac Lifshitz limit
and 1D nonlocal counting operator.

Uses only numpy, sympy, mpmath, and the Python standard library (zero scipy,
zero matplotlib). Every numerical tolerance and symbolic identity is verified
deterministically.
"""
import math
from math import factorial
import numpy as np
import sympy as sp
import mpmath as mp


def require(cond, msg="verification check failed"):
    if not cond:
        raise RuntimeError(msg)


def check_sympy_identities():
    print("[1] SymPy exact symbolic identities")
    t, s, kx, ky, D, E, q = sp.symbols("t s kx ky D E q", real=True)
    # 1. Completed square under s^2 = 1 - t^2
    lhs = (t * kx - E) ** 2 - (kx ** 2 + ky ** 2 + D ** 2)
    rhs = -(s ** 2 * (kx + t * E / s ** 2) ** 2 + ky ** 2 + D ** 2 - E ** 2 / s ** 2)
    diff_sq = sp.simplify((lhs - rhs).subs(s ** 2, 1 - t ** 2))
    require(diff_sq == 0, f"completed square residual {diff_sq}")

    # 2. Exact matrix inverse of H_0(kx, ky) - E*I
    I2 = sp.eye(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    H0_minus_E = t * kx * I2 + kx * sx + ky * sy + D * sz - E * I2
    kx_sub = q - t * E / s ** 2
    N_mat = (
        (E / s ** 2) * (I2 - t * sx)
        + D * sz
        + q * (sx - t * I2)
        + ky * sy
    )
    denom = s ** 2 * q ** 2 + ky ** 2 + D ** 2 - E ** 2 / s ** 2
    diff_mat = sp.expand(s ** 4 * (H0_minus_E.subs(kx, kx_sub) * N_mat - denom * I2))
    require(sp.simplify(diff_mat.subs(s ** 2, 1 - t ** 2)) == sp.zeros(2, 2), "matrix inverse diff")

    # 3. Determinant of constant matrix M(s, E) = (E/s^2)(I - t*sx) + D*sz
    M_const = (E / s ** 2) * (I2 - t * sx) + D * sz
    det_diff = sp.expand(s ** 4 * (M_const.det() - (E ** 2 / s ** 2 - D ** 2)))
    require(sp.simplify(det_diff.subs(s ** 2, 1 - t ** 2)) == 0, "det_M diff")

    # 4. Limiting spin projectors P_- and P_+
    P_minus = sp.Rational(1, 2) * (I2 - sx)
    P_plus = sp.Rational(1, 2) * (I2 + sx)
    require(sp.simplify(D * (I2 - sx) - 2 * D * P_minus) == sp.zeros(2, 2), "P_minus scale")
    require(sp.simplify(D * (I2 + sx) - 2 * D * P_plus) == sp.zeros(2, 2), "P_plus scale")
    require(sp.simplify(P_minus * P_minus - P_minus) == sp.zeros(2, 2), "P_minus idem")
    require(sp.simplify(P_plus * P_plus - P_plus) == sp.zeros(2, 2), "P_plus idem")
    require(sp.simplify(P_minus * P_plus) == sp.zeros(2, 2), "P_minus P_plus ortho")
    print("  completed_square=0, matrix_inverse=0, det_M=E^2/s^2-D^2, P_-^2=P_- PASS")


def check_mpmath_identities():
    print("[2] 50-digit mpmath Fourier and Bessel kernel identities")
    mp.mp.dps = 50
    for h_str, x_str in [("1.0", "0.7"), ("1.41421356", "0.25"), ("0.2", "1.5")]:
        h = mp.mpf(h_str)
        x = mp.mpf(x_str)
        # 1/(2*pi) * int_{-inf}^{inf} cos(q x)/sqrt(q^2 + h^2) dq == K_0(h|x|)/pi
        # Split oscillatory integral using substitution q = h*sinh(u):
        # int_0^inf cos(h x sinh(u)) du = K_0(h x), verified directly via truncated quad + analytic tail
        # Direct quadrature on [0, 40] + asymptotic check via exp-damped contour / rational check at x=0?
        # Even cleaner: int_{-inf}^{inf} exp(-y^2) * ...? Use the exact Laplace representation:
        # (q^2 + h^2)^(-1/2) = (1/sqrt(pi)) * int_0^inf t^(-1/2) exp(-t*(q^2 + h^2)) dt
        # whose x-Fourier transform is (1/pi) * int_0^inf (2t)^(-1) exp(-t*h^2 - x^2/(4t)) dt = K_0(h|x|)/pi!
        lap = (1 / mp.pi) * mp.quad(
            lambda u: mp.exp(-mp.exp(u) * h ** 2 - x ** 2 / (4 * mp.exp(u))) / 2,
            [-30, -5, 0, 5, 30],
        )
        exact = mp.besselk(0, h * abs(x)) / mp.pi
        err = abs(lap - exact)
        require(err < mp.mpf("1e-40"), f"Laplace-K0 mismatch {err}")

    # Check elementary lower bound K_0(u) >= exp(-1) * log(1/u) for u in (0, 1)
    for u_str in ["0.001", "0.05", "0.25", "0.8"]:
        u = mp.mpf(u_str)
        k0u = mp.besselk(0, u)
        lb = mp.exp(-1) * mp.log(1 / u)
        require(k0u >= lb, f"K0 lower bound failed at u={u}: {k0u} < {lb}")

    # Check int_0^inf 0.5 * log(1 + a^2/r^2) dr == pi * a / 2
    for a_str in ["0.1", "0.5", "1.3"]:
        a = mp.mpf(a_str)
        val = mp.quad(lambda r: mp.mpf("0.5") * mp.log(1 + a ** 2 / r ** 2), [0, a, 10 * a, 1000 * a, mp.inf])
        err = abs(val - mp.pi * a / 2)
        require(err < mp.mpf("1e-25"), f"log integral mismatch {err}")
    print("  1D/2D K0 Laplace transform, K0 >= e^-1 log(1/u), and L1-diff integral PASS")


def k0_array_mp(vals):
    """Evaluate K_0 on a 1D numpy array of positive floats using mpmath (fast for ~400 points)."""
    mp.mp.dps = 25
    return np.array([float(mp.besselk(0, float(v))) for v in vals], dtype=np.float64)


def tz_midpoint_eigs(W_func, a, b, z=1.0, D=1.0, N=350, top_k=6):
    """Midpoint quadrature for T_z = D * sqrt(W) * (p_x^2 + 2*D*z)^(-1/2) * sqrt(W) on [a, b]."""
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
    evs = np.linalg.eigvalsh(T)
    return np.sort(evs)[::-1][:top_k]


def make_ky_grid():
    """Multi-scale Gauss-Legendre grid resolving both k_y ~ s (Green peak) and k_y ~ 1 (potential)."""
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
    """Evaluate int phi_a(x) exp(-x^2/2) exp(-i k x) dx on Gauss-Hermite nodes."""
    H = np.zeros((M, len(nodes)))
    H[0] = 1.0
    if M > 1:
        H[1] = 2.0 * nodes
    for a in range(1, M - 1):
        H[a + 1] = 2.0 * nodes * H[a] - 2.0 * a * H[a - 1]
    norms = np.array([(math.pi ** 0.25) * math.sqrt((2.0 ** a) * factorial(a)) for a in range(M)])
    W_H = (H / norms[:, None]) * weights[None, :]
    return W_H @ np.exp(-1j * np.outer(nodes, ks))


def shifted_bs_gaussian(s, z=1.0, D=1.0, positive_tilt=True):
    """Compute top eigenvalues of s^2 * K_E for Gaussian U = exp(-x^2 - y^2) in shifted Hermite basis."""
    Mx, My = 20, 6
    xh, wh = np.polynomial.hermite.hermgauss(50)
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)
    qx_1d = 9.0 * gl_x
    wqx = 9.0 * gl_w
    ky_1d, wky = make_ky_grid()

    Gx = hermite_fourier_factors(Mx, xh, wh, qx_1d)
    Gy = hermite_fourier_factors(My, xh, wh, ky_1d)

    vt = math.sqrt(1.0 - s * s) if positive_tilt else -math.sqrt(1.0 - s * s)
    E_over_s2 = D / s - s * z
    QX, KY = np.meshgrid(qx_1d, ky_1d, indexing="ij")
    qx = QX.ravel()
    ky = KY.ravel()
    kx = qx - vt * E_over_s2
    wk = np.outer(wqx, wky).ravel() / ((2.0 * math.pi) ** 2)

    V = (Gx[:, None, :, None] * Gy[None, :, None, :]).reshape(Mx * My, len(kx))

    pos_denom = s * s * qx ** 2 + ky ** 2 + (s * s) * (2.0 * D * z - s * s * z * z)
    c0 = E_over_s2 - vt * qx
    K00 = (V.conj() * ((c0 + D) / pos_denom * wk)[None, :]) @ V.T
    K11 = (V.conj() * ((c0 - D) / pos_denom * wk)[None, :]) @ V.T
    K01 = (V.conj() * ((kx - 1j * ky) / pos_denom * wk)[None, :]) @ V.T
    K10 = (V.conj() * ((kx + 1j * ky) / pos_denom * wk)[None, :]) @ V.T
    K = np.block([[K00, K01], [K10, K11]])
    K = 0.5 * (K + K.conj().T)
    evs = np.sort(np.linalg.eigvalsh(K))[::-1][:4]
    return (s ** 2) * evs


def shifted_bs_asymmetric(s, z=1.0, D=1.0):
    """Compute top eigenvalues of s^2 * K_E for asymmetric U(x,y) in shifted Hermite basis."""
    Mx, My = 18, 6
    xh, wh = np.polynomial.hermite.hermgauss(50)
    gl_x, gl_w = np.polynomial.legendre.leggauss(56)
    qx_1d = 9.0 * gl_x
    wqx = 9.0 * gl_w
    ky_1d, wky = make_ky_grid()

    vt = math.sqrt(1.0 - s * s)
    E_over_s2 = D / s - s * z
    QX, KY = np.meshgrid(qx_1d, ky_1d, indexing="ij")
    qx = QX.ravel()
    ky = KY.ravel()
    kx = qx - vt * E_over_s2
    wk = np.outer(wqx, wky).ravel() / ((2.0 * math.pi) ** 2)

    fx = 1.0 + 0.4 * np.tanh(xh - 0.2)
    gy = 0.25 * np.sin(xh + 0.3)
    Gx_fx = hermite_fourier_factors(Mx, xh, wh * fx, qx_1d)
    Gx_1 = hermite_fourier_factors(Mx, xh, wh, qx_1d)
    Gy_1 = hermite_fourier_factors(My, xh, wh, ky_1d)
    Gy_gy = hermite_fourier_factors(My, xh, wh * gy, ky_1d)
    V = (
        Gx_fx[:, None, :, None] * Gy_1[None, :, None, :]
        + Gx_1[:, None, :, None] * Gy_gy[None, :, None, :]
    ).reshape(Mx * My, len(kx))

    pos_denom = s * s * qx ** 2 + ky ** 2 + (s * s) * (2.0 * D * z - s * s * z * z)
    c0 = E_over_s2 - vt * qx
    K00 = (V.conj() * ((c0 + D) / pos_denom * wk)[None, :]) @ V.T
    K11 = (V.conj() * ((c0 - D) / pos_denom * wk)[None, :]) @ V.T
    K01 = (V.conj() * ((kx - 1j * ky) / pos_denom * wk)[None, :]) @ V.T
    K10 = (V.conj() * ((kx + 1j * ky) / pos_denom * wk)[None, :]) @ V.T
    K = np.block([[K00, K01], [K10, K11]])
    K = 0.5 * (K + K.conj().T)
    evs = np.sort(np.linalg.eigvalsh(K))[::-1][:4]
    return (s ** 2) * evs


def asym_W(xs):
    """Exact y-integral W(x) = int_R exp(-(x^2+y^2))*(1+0.4*tanh(x-0.2)+0.25*sin(y+0.3))^2 dy."""
    yh, wy = np.polynomial.hermite.hermgauss(40)
    A = 1.0 + 0.4 * np.tanh(xs - 0.2)
    s_y = 0.25 * np.sin(yh + 0.3)
    i0 = float(np.sum(wy))
    i1 = float(np.sum(wy * s_y))
    i2 = float(np.sum(wy * s_y ** 2))
    return np.exp(-xs ** 2) * ((A ** 2) * i0 + 2.0 * A * i1 + i2)


def check_lifshitz_convergence():
    print("[3] Joint Lifshitz limit s -> 0+ convergence to T_1 (Gaussian & non-symmetric)")
    tz_gauss = tz_midpoint_eigs(lambda x: math.sqrt(math.pi) * np.exp(-x ** 2), -5.0, 5.0, z=1.0, D=1.0, N=360, top_k=4)
    print(f"  Gaussian T_1 target top3: {np.round(tz_gauss[:3], 6)}")
    prev_err = 10.0
    for s in [0.40, 0.20, 0.10, 0.05, 0.02, 0.01, 0.005]:
        evs_pos = shifted_bs_gaussian(s, z=1.0, D=1.0, positive_tilt=True)
        evs_neg = shifted_bs_gaussian(s, z=1.0, D=1.0, positive_tilt=False)
        require(np.max(np.abs(evs_pos - evs_neg)) < 1e-10, "pos/neg tilt mismatch")
        err = float(np.max(np.abs(evs_pos[:3] - tz_gauss[:3])))
        ratio = err / (s * math.log(2.0 / s))
        print(f"  s={s:5.3f}: s^2*mu={np.round(evs_pos[:3], 6)}, max_err={err:.5f}, err/(s log(2/s))={ratio:.3f}")
        require(err < prev_err, "Gaussian convergence not monotone")
        prev_err = err
    require(prev_err < 0.015, "Gaussian convergence err too large")

    tz_asym = tz_midpoint_eigs(asym_W, -5.0, 5.0, z=1.0, D=1.0, N=360, top_k=4)
    print(f"  Asymmetric T_1 target top3: {np.round(tz_asym[:3], 6)}")
    prev_err_a = 10.0
    for s in [0.20, 0.10, 0.05, 0.02, 0.005]:
        evs_a = shifted_bs_asymmetric(s, z=1.0, D=1.0)
        err_a = float(np.max(np.abs(evs_a[:3] - tz_asym[:3])))
        ratio_a = err_a / (s * math.log(2.0 / s))
        print(f"  asym s={s:5.3f}: s^2*mu={np.round(evs_a[:3], 6)}, max_err={err_a:.5f}, err/(s log(2/s))={ratio_a:.3f}")
        require(err_a < prev_err_a, "Asymmetric convergence not monotone")
        prev_err_a = err_a
    require(prev_err_a < 0.020, "Asymmetric convergence err too large")


def check_unit_square_and_2d():
    print("[4] Unit-square Dirichlet/Neumann bracketing & g=2, g=7 state counts")
    for z in [1.0, 0.01]:
        evs = tz_midpoint_eigs(lambda x: np.ones_like(x), 0.0, 1.0, z=z, D=1.0, N=400, top_k=6)
        print(f"  Unit square T_z (z={z}):")
        for j in range(1, 7):
            lb = 1.0 / math.sqrt((j * math.pi) ** 2 + 2.0 * z)
            ub = 1.0 / math.sqrt(((j - 1) * math.pi) ** 2 + 2.0 * z)
            val = float(evs[j - 1])
            require(lb <= val <= ub, f"Bracket violated at z={z}, j={j}: {lb} <= {val} <= {ub}")
            print(f"    j={j}: {lb:.6f} <= {val:.6f} <= {ub:.6f}")
        if z == 1.0:
            require(evs[1] > 1.0 / 7.0 > evs[2] > evs[3], "g=7 count violated")
            print(f"    g=7, z=1: n_>(1/7, T_1) = {int(np.sum(evs > 1.0 / 7.0))} in [2, 3] PASS")
        if z == 0.01:
            require(evs[0] > 0.5 > evs[1], "g=2 z=0.01 count violated")
            print(f"    g=2, z=0.01: n_>(1/2, T_0.01) = {int(np.sum(evs > 0.5))} == 1 PASS")

    # Uniform check of lambda_2(T_z) <= 1/pi < 1/2 down to z = 1e-4
    for z in [1e-4, 1e-3, 1e-2, 1e-1, 1.0]:
        evs = tz_midpoint_eigs(lambda x: np.ones_like(x), 0.0, 1.0, z=z, D=1.0, N=300, top_k=3)
        require(evs[1] <= 1.0 / math.pi < 0.5, f"uniform lambda_2 cap violated at z={z}")
    print(f"  Uniform lambda_2(T_z) <= 1/pi = {1.0/math.pi:.6f} < 0.5 verified down to z=1e-4 PASS")

    # Direct 2D unit-square Legendre-basis check at small s=0.05, 0.02
    # Multi-scale GL grid in qx resolves both small-z peak sqrt(2z) and sinc tail
    def unit_sq_2d(s, mode, z_val=1.0, Mx=12, My=4, order=14, qmax=24.0):
        xl, wl = np.polynomial.legendre.leggauss(28)
        x01 = 0.5 * (xl + 1.0)
        w01 = 0.5 * wl
        M_max = max(Mx, My)
        P = np.zeros((M_max, len(xl)))
        P[0] = 1.0
        P[1] = xl
        for n in range(1, M_max - 1):
            P[n + 1] = ((2 * n + 1) * xl * P[n] - n * P[n - 1]) / (n + 1)
        for n in range(M_max):
            P[n] *= math.sqrt(2 * n + 1)
        Wx = P[:Mx] * w01[None, :]
        Wy = P[:My] * w01[None, :]

        q_edges = [0.0, 0.02, 0.1, 0.4, 1.5, 6.0, qmax]
        gx, gw = np.polynomial.legendre.leggauss(order)
        qpts, qwts = [], []
        for lo, hi in zip(q_edges[:-1], q_edges[1:]):
            qpts.append(0.5 * (lo + hi) + 0.5 * (hi - lo) * gx)
            qwts.append(0.5 * (hi - lo) * gw)
        qp = np.concatenate(qpts)
        qw = np.concatenate(qwts)
        qx_1d = np.concatenate((-qp[::-1], qp))
        wqx = np.concatenate((qw[::-1], qw))

        ky_1d, wky = make_ky_grid()
        gl_o, gl_ow = np.polynomial.legendre.leggauss(order)
        ko = 0.5 * (12.0 + qmax) + 0.5 * (qmax - 12.0) * gl_o
        wko = 0.5 * (qmax - 12.0) * gl_ow
        ky_1d = np.concatenate((-ko[::-1], ky_1d, ko))
        wky = np.concatenate((wko[::-1], wky, wko))

        QX, KY = np.meshgrid(qx_1d, ky_1d, indexing="ij")
        qx = QX.ravel()
        ky = KY.ravel()
        wk = np.outer(wqx, wky).ravel() / ((2.0 * math.pi) ** 2)
        Gx = Wx @ np.exp(-1j * np.outer(x01, qx_1d))
        Gy = Wy @ np.exp(-1j * np.outer(x01, ky_1d))
        V = (Gx[:, None, :, None] * Gy[None, :, None, :]).reshape(Mx * My, len(qx))

        vt = math.sqrt(1.0 - s * s)
        if mode == "E=0":
            E_over_s2 = 0.0
            pos_denom = s * s * qx ** 2 + ky ** 2 + 1.0
        else:
            E_over_s2 = 1.0 / s - s * z_val
            pos_denom = s * s * qx ** 2 + ky ** 2 + (s * s) * (2.0 * z_val - s * s * z_val * z_val)
        kx_shift = qx - vt * E_over_s2
        c0 = E_over_s2 - vt * qx
        K00 = (V.conj() * ((c0 + 1.0) / pos_denom * wk)[None, :]) @ V.T
        K11 = (V.conj() * ((c0 - 1.0) / pos_denom * wk)[None, :]) @ V.T
        K01 = (V.conj() * ((kx_shift - 1j * ky) / pos_denom * wk)[None, :]) @ V.T
        K10 = (V.conj() * ((kx_shift + 1j * ky) / pos_denom * wk)[None, :]) @ V.T
        K = np.block([[K00, K01], [K10, K11]])
        K = 0.5 * (K + K.conj().T)
        return np.sort(np.linalg.eigvalsh(K))[::-1][:4] * (s ** 2)

    for s in [0.05, 0.02]:
        for label, mode, zv in [("E=0", "E=0", 0.0), ("z=1", "z", 1.0), ("z=0.01", "z", 0.01)]:
            evs = unit_sq_2d(s, mode, zv)
            print(f"  2D unit square s={s:.2f}, {label:6s}: s^2*mu={np.round(evs, 5)}")
            if label == "E=0":
                require(evs[0] < 1.0 / 7.0 < 0.5, f"E=0 bound failed at s={s}")
            elif label == "z=1":
                require(evs[1] > 1.0 / 7.0 and evs[3] < 1.0 / 7.0 and evs[0] < 0.5, f"z=1 bound failed at s={s}")
            elif label == "z=0.01":
                require(evs[0] > 0.5 and evs[1] < 0.5, f"z=0.01 bound failed at s={s}")

    # Refinement sensitivity checks at s=0.02 across E=0, z=1, z=0.01 (basis Mx=12->16, My=4->6, order=14->20, qmax=24->36)
    for label, mode, zv, tol in [("E=0", "E=0", 0.0, 5e-3), ("z=1", "z", 1.0, 1e-3), ("z=0.01", "z", 0.01, 1e-3)]:
        evs_base = unit_sq_2d(0.02, mode, zv, Mx=12, My=4, order=14, qmax=24.0)
        evs_ref = unit_sq_2d(0.02, mode, zv, Mx=16, My=6, order=20, qmax=36.0)
        ref_diff = float(np.max(np.abs(evs_ref - evs_base)))
        print(f"  2D unit square s=0.02, {label:6s} refined (16,6,20,36): {np.round(evs_ref, 5)}, diff={ref_diff:.5f}")
        require(ref_diff < tol, f"2D unit square refinement diff too large at {label}: {ref_diff}")
        if mode == "E=0":
            require(float(np.max(evs_ref)) <= 0.02, f"E=0 norm bound 0.02 violated: {evs_ref}")


def main():
    check_sympy_identities()
    check_mpmath_identities()
    check_lifshitz_convergence()
    check_unit_square_and_2d()
    print("ALL PASS")


if __name__ == "__main__":
    main()
