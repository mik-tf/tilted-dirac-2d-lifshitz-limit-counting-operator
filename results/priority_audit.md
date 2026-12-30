# Cross-Family Adversarial Priority Audit (MT-433)

Paper: tilted-dirac-2d-lifshitz-limit-counting-operator
Date: 2026-12-30
Author model family: Gemini (Google)
Priority auditor model family: ChatGPT (OpenAI)

## Scope and Method

An independent opposite-family adversarial priority audit was conducted across the full proof bodies and intermediate estimates of the adjacent literature on weakly coupled two-dimensional Schrödinger operators (Simon 1976, `doi:10.1016/0003-4916(76)90038-5`), periodic gap-edge bound-state estimates (Zelenko 2015, `arXiv:1505.07381`), untilted planar Dirac threshold obstructions (Erdoğan and Green 2016, `arXiv:1606.00871`), and tilted Dirac Coulomb/waveguide papers (`doi:10.1016/j.physe.2021.114957`).

- **Fixed-tilt weak-coupling baseline excluded from headline novelty:** Weak-coupling exponential binding `exp(-1 / (c(t) v))` at fixed tilt `|t| < 1` is treated solely as motivating background in Section 1.
- **Proof bodies and intermediate estimates verified distinct:** None of the surveyed works take the joint Type-I to Type-II Lifshitz limit `t -> 1^-` (`s = sqrt(1 - t^2) -> 0^+`) along `v = g s^2`, use the escaping momentum boost `M_beta` (`beta = -t E / s^2`), obtain the `D (I - sigma_x) = 2 D P_-` rank-one spin collapse doubling `1/(2*pi)` to `1/pi`, or derive the 1D nonlocal counting operator `T_z = D sqrt(W) (p_x^2 + 2 D z)^{-1/2} sqrt(W)` and its unit-square bracketing / `g = 2` full-gap single-state theorem.

Verdict: PASS (CLEAR, no collision)
