# Joint Type-I to Type-II Lifshitz scaling limit and one-dimensional nonlocal counting operator for two-dimensional massive tilted Dirac fermions

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25840103.svg)](https://doi.org/10.5281/zenodo.25840103)

(DOI: [10.5281/zenodo.25840103](https://doi.org/10.5281/zenodo.25840103))

Spectral asymptotics, operator-norm convergence, Lean 4 formalization, and zero-libm C99 verification for the two-dimensional massive tilted Dirac operator `H(t, v) = t(-i d_x) I + (-i d_x) sigma_x + (-i d_y) sigma_y + D sigma_z - v U(x, y) I` in the joint Type-I to Type-II Lifshitz limit `t -> 1^-` (`s = sqrt(1 - t^2) -> 0^+`) along `v = g s^2`.

## Main results

- **Scaled operator-norm convergence (Theorem 1.1):** At `E = D s - s^3 z` (`z > 0`), conjugating the scaled Birman-Schwinger operator `s^2 K_E` by the unitary momentum boost `M_beta` (`beta = -t E / s^2`) yields `|| s^2 M_beta^* K_E M_beta - (J T_z J^*) \otimes P_- ||_{\mathrm{op}} = O(s \log(2/s))`, where `T_z = D \sqrt{W} (p_x^2 + 2 D z)^{-1/2} \sqrt{W}` on `L^2(\mathbb{R})` (`W(x) = \int U(x,y)\,dy`) and `P_\pm = (I \pm \sigma_x)/2`.
- **Exact gap-state counting law (Theorem 1.2):** Whenever `1/g \notin \sigma(T_z)`, for all sufficiently small `s > 0`, `H(t, g s^2)` has no discrete eigenvalues in `(-D s, 0]` and exactly `n_>(1/g, T_z)` eigenvalues (with multiplicity) in `[0, D s - s^3 z)`.
- **Unit-square bracketing and exact single-state regime (Theorem 1.3):** For `D = 1` and `U = 1_{[0,1]^2}`, `((j \pi)^2 + 2z)^{-1/2} \le \lambda_j(T_z) \le (((j-1)\pi)^2 + 2z)^{-1/2}` for all `j >= 1, z > 0`. For all sufficiently small `s > 0`, this yields between `2` and `3` bound states in `[0, s - s^3)` at `g = 7, z = 1`, and via rank-two spin/constant-mode logarithmic subtraction followed by a rank-one positive upper bound, **exactly 1** simple bound state in the entire gap `(-s, s)` at `g = 2`.

## Contents

- `tilted-dirac-2d-lifshitz-limit-counting-operator.pdf` and `paper.md`: the research paper.
- `intro/`: companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/make_intro_figure.py`, `intro/figures/fig1_tilted_lifshitz_overview.pdf`).
- `figures/`: manuscript figures and generator (`figures/make_figures.py`).
- `lean/`: Lean 4.36.0 formalization (`lean/TiltedDirac.lean`, `lean/Challenge.lean`, `lean/AxiomsCheck.lean`, `lean/lakefile.lean`, `lean/lake-manifest.json`, `lean/lean-toolchain`).
- `code/`: pure-Python verification suite (`code/verify.py`, `code/run_all.py`), standalone zero-libm C99 integer/rational certifier (`code/certify_tilted_dirac.c`, `code/run_c99_cert.sh`, `code/c99_parity_receipt.txt`).
- `results/`: verification outputs (`results/verify_output.txt`, `results/c99_cert.txt`, `results/lean_verify.txt`, `results/boundary_scan.txt`, `results/SHA256SUMS`).
- `PROVENANCE.md`: timeline, authorship, and verification record.

## Verification

With Python 3 (`numpy`, `sympy`, `mpmath`), GCC, and Lean 4.36.0 (`lake`, `leanchecker`):

```bash
OMP_NUM_THREADS=1 nice -n 19 python3 code/run_all.py
bash code/run_c99_cert.sh
cd lean && lake build && lake env lean AxiomsCheck.lean && lake env leanchecker TiltedDirac
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean files are under the MIT license (`LICENSE`).
