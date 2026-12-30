# Provenance

Paper: "Joint Type-I to Type-II Lifshitz scaling limit and one-dimensional nonlocal counting operator for two-dimensional massive tilted Dirac fermions", author Michaël Perreault. Dates are local time (UTC-5). Commits are those of the research repository.

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Qwen (Alibaba)
Priority auditor model family: ChatGPT (OpenAI)

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-30 | Symbolic CAS verification (`code/verify.py`), 50-digit `mpmath` Bessel/Fourier identities, shifted-Hermite and shifted-Legendre Birman-Schwinger convergence (`s = 0.40 .. 0.005`) for Gaussian and asymmetric potentials, and unit-square spectrum checks (`z = 1.0, 0.01, 1e-4`). | the commits that add this folder |
| 2026-12-30 | Standalone zero-libm C99 integer/rational certifier (`code/certify_tilted_dirac.c`, `code/run_c99_cert.sh`, `code/c99_parity_receipt.txt`), verifying 900 Pythagorean-triple completed-square and determinant checks, unit-square integer cross-products, `FMA=0`, zero `libm` symbols, byte-identical `-O0 == -O2 == UBSan` output across GCC 13.3.0 and GCC 15.2.0, and rejection of 5/5 sabotaged mutants (`results/c99_cert.txt`). | the commits that add this folder |
| 2026-12-30 | Lean 4.36.0 formalization (`lean/TiltedDirac.lean`, `lean/Challenge.lean`, `lean/AxiomsCheck.lean`), verified with zero `sorry`, standard axioms only, and `lake env leanchecker TiltedDirac` exit 0 (`results/lean_verify.txt`). | the commits that add this folder |
| 2026-12-30 | Manuscript (`paper.md`), companion introduction (`intro/intro.md`), publication figures (`figures/make_figures.py`, `intro/figures/make_intro_figure.py`), boundary-hypothesis audit (`results/boundary_scan.txt`), literature/news/Zulip/bibliography checks, cross-family refereeing, and SHA-256 manifest (`results/SHA256SUMS`). | the commits that add this folder |

Working records (literature, news, Zulip, and bibliography checks) are kept outside any public release file list. The certified program outputs and SHA-256 checksums are in `results/` and `results/SHA256SUMS`.

## Authorship

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- AI tools were used under the author's direction, as described in the paper (`Gemini (Google)`, `ChatGPT (OpenAI)` and `Qwen (Alibaba)`). None of them is a named author.
- Prior work by others is cited in the paper.

## Unformalized-Prose Lemma Inventory

- **Theorem 1.1 & Lemma 2.2** (`new`, operator-norm `O(s log(2/s))` convergence via Fourier inversion, Schur box decomposition, and `L^1` Bessel kernel difference): analytic operator-norm proof in prose; algebraic/determinant/Fourier identities verified symbolically and numerically in `code/verify.py` and `lean/TiltedDirac.lean`; independently refereed by ChatGPT (OpenAI) and writing-reviewed by Qwen (Alibaba).
- **Theorem 1.2** (`new`, gap-state counting law and lower-gap exclusion via Kato-Seiler-Simon Schatten compactness, Birman-Schwinger monotonicity, and `K_E <= K_0` form bound): analytic proof in prose; checked numerically in `code/verify.py`; independently refereed by ChatGPT (OpenAI) and writing-reviewed by Qwen (Alibaba).
- **Lemma 4.1 & Theorem 1.3 analytic steps** (`new`, Laplace integral representation for `(p_x^2 + 2z)^{-1/2}`, Dirichlet-Neumann form bracketing, and uniform `log(1/h)` subtraction across `z in (0, 1/2)`): analytic proof in prose; abstract codimension-one exclusion (`codim1_rank1_exclusion`) and counting implications (`unit_square_g7_count_implication`, `unit_square_g2_count_implication`) formalized in `lean/TiltedDirac.lean` and integer-certified in `code/certify_tilted_dirac.c`; independently refereed by ChatGPT (OpenAI) and writing-reviewed by Qwen (Alibaba).

## Cross-Family Adversarial Priority Audit

Priority auditor model family: ChatGPT (OpenAI).
Scope: Full proof bodies and intermediate estimates of Simon (1976), Zelenko (2015), Erdogan and Green (2016), and tilted Dirac Coulomb/waveguide literature were inspected directly. Fixed-tilt weak-coupling logarithms are excluded as headline claims, confirming no prior proof covers the joint Type-I to Type-II Lifshitz limit `t -> 1^-`, `v = g s^2` and surviving 1D nonlocal counting operator `T_z`.
Outcome: PASS (CLEAR, no collision).
