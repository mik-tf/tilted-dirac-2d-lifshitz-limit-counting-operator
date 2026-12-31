---
title: "When a Tilted Quantum Valley Escapes to Infinity: Surviving Bound States at the Type-II Threshold"
author: "Michaël Perreault"
description: "A plain-English introduction to the joint Type-I to Type-II Lifshitz scaling limit and surviving one-dimensional nonlocal counting operator for two-dimensional massive tilted Dirac fermions."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "When a tilted quantum valley escapes to infinity"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Tilting a two-dimensional Dirac cone stretches the energy landscape in one direction until, at a critical tilt speed, the energy gap snaps shut and the minimum of the upper band slides away to infinite momentum. Yet if an attractive potential well shrinks in exact step with the closing gap, its transverse motion collapses in the boosted Birman-Schwinger channel onto a single profile and leaves behind an exact one-dimensional nonlocal operator that counts every bound state deeper than a fixed cubic scale $D s - s^3 z$ for sufficiently small gap parameter $s$ away from thresholds. For the unit-square well at $g = 2$, the surviving state count sharpens to exactly one bound state across the entire collapsing gap. It accompanies the research paper *Joint Type-I to Type-II Lifshitz scaling limit and one-dimensional nonlocal counting operator for two-dimensional massive tilted Dirac fermions*.

**Keywords.** tilted Dirac fermions, Lifshitz transition, bound states, Birman-Schwinger operator, nonlocal counting operator.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25840103](https://doi.org/10.5281/zenodo.25840103). Preprint. CC BY 4.0.*

# Tilting the Dirac cone toward the Lifshitz cliff {#sec.intro}

In graphene-like materials and organic conductors [Kob07, Goer08], electrons behave like two-dimensional relativistic Dirac particles whose energy-momentum relation forms a gapped cone. Adding a tilt velocity $t \in (-1, 1)$ leans the cone sideways along the $x$-axis. As long as $|t| < 1$ (the Type-I regime), the upper and lower energy sheets remain separated by an open spectral gap $(-D s, D s)$, where $D > 0$ is the mass and $s = \sqrt{1 - t^2}$.

At any fixed tilt $|t| < 1$, a weak attractive potential well $v U(x, y)$ behaves much like a flat two-dimensional Schrödinger well [Sim76]: it traps a single bound state with an exponentially tiny binding energy. As $t$ approaches the Type-II threshold $1^-$, however, two dramatic shifts occur at once. First, the spectral gap $(-D s, D s)$ collapses linearly toward zero. Second, the bottom of the upper energy valley races away to $k_x^* = -t D / s \to -\infty$, while the valley curvature flattens cubically along $k_x$ like $s^3 / D$.

![Gap collapse, escaping momentum valley, and critical parabolic scaling curves for two-dimensional massive tilted Dirac fermions at $D = 1$. Panel (a) shows the spectral gap edges $\pm s = \pm\sqrt{1 - t^2}$ (green curves enclosing the shaded gap) shrinking to zero while the longitudinal valley momentum $|k_x^*| = t / s$ (orange curve, right axis) escapes toward infinity as $t \to 1^-$. Panel (b) plots the critical parabolic potential curves $v = 2 s^2$ (exactly one bound state in $(-s, s)$ for the unit-square well $U = \mathbf{1}_{\lbrack 0, 1\rbrack^2}$ and sufficiently small $s > 0$) and $v = 7 s^2$ (two to three bound states deeper than $s^3$ for small $s > 0$).](figures/fig1_tilted_lifshitz_overview.pdf)

Figure 1 shows how the shrinking gap and the escaping momentum valley work together along the parabolic curve $v = g s^2$. Because the potential depth scales like $s^2$ while the longitudinal dispersion curvature softens like $s^3$, a well of strength $v = g s^2$ probes the cubic energy depth $E = D s - s^3 z$ ($z > 0$) right beneath the upper band edge.

# Why one dimension survives when two dimensions collapse {#sec.reduction}

In the Birman-Schwinger picture, each bound state of $H(t, g s^2)$ below the test energy $E = D s - s^3 z$ corresponds to an eigenvalue of the scaled operator $s^2 K_E$ crossing above the coupling cutoff $1/g$ as $E$ rises from $0$. Thus, counting bound states below $D s - s^3 z$ reduces to counting how many eigenvalues of the limiting operator exceed the threshold $1/g$.

To track this operator as the valley escapes to $k_x^* \to -\infty$, we shift the momentum origin via a unitary plane-wave boost of parameter $\beta = -t E / s^2$ (which differs from $k_x^* = -t D / s$ by $t s z = O(s)$). Once centered near the moving valley, the boosted Birman-Schwinger operator $s^2 K_E$ reveals a sharp separation between the two directions on $\{x : W(x) > 0\}$: along $y$, the Birman-Schwinger channel collapses onto the single normalized transverse profile $\sqrt{U(x, y)/W(x)}$ (where $W(x) = \int_{\mathbb{R}} U(x, y)\,dy$), and in spin space the $2 \times 2$ matrix collapses onto a single rank-one projection $P_- = \frac{1}{2}(I - \sigma_x)$ (giving a crucial factor of $2$ that turns $1/(2\pi)$ into $1/\pi$).

What remains along $x$ is the one-dimensional nonlocal counting operator
$$T_z = D \sqrt{W} \, (p_x^2 + 2 D z)^{-1/2} \, \sqrt{W}, \qquad p_x := -i\partial_x,$$
where $p_x$ is the one-dimensional momentum operator and the integral kernel of $T_z$ involves the modified Bessel function $\frac{D}{\pi} K_0(\sqrt{2 D z}|x - x'|)$. Whenever $1/g$ is not an eigenvalue of $T_z$, the exact number of bound states of $H(t, g s^2)$ below $D s - s^3 z$ equals the number of eigenvalues of $T_z$ strictly exceeding the cutoff $1/g$, while the entire lower half-gap $(-D s, 0]$ stays completely free of eigenvalues for small $s$.

# Counting states on a square well {#sec.square}

For the unit-square potential $U = \mathbf{1}_{[0, 1]^2}$ at $D = 1$, comparing $T_z$ with Dirichlet and Neumann Laplacians on $(0, 1)$ encloses every eigenvalue $\lambda_j(T_z)$ cleanly between $((j\pi)^2 + 2z)^{-1/2}$ and $(((j-1)\pi)^2 + 2z)^{-1/2}$. At $g = 7$ and $z = 1$, this brackets the number of bound states deeper than $s^3$ between $2$ and $3$.

At $g = 2$, the situation is sharper still: testing $T_z$ on the constant mode produces at least one bound state near the top of the gap, while subtracting the constant logarithmic mode and bounding the orthogonal complement by the Neumann cap $1/\pi < 1/2$ rules out any second state all the way up to the gap edge $+s$. Thus, for all sufficiently small $s > 0$, the unit-square well at $v = 2 s^2$ traps **exactly one** bound state in the entire gap $(-s, s)$.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Barry Simon, whose weak-coupling planar bound-state analysis in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], together with L. Zelenko's periodic gap-edge bound-state estimates [Zel15] and M. B. Erdoğan and W. R. Green's planar Dirac threshold classification [EG16], established the fixed-dispersion spectral framework on which the research paper builds.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full proofs, Schur and Hilbert-Schmidt operator estimates, Lean 4 formalization, and zero-libm C99 and pure-Python verification details are given in the accompanying research paper *Joint Type-I to Type-II Lifshitz scaling limit and one-dimensional nonlocal counting operator for two-dimensional massive tilted Dirac fermions*.

# References {#sec.refs .unnumbered}

**[EG16]** M. B. Erdoğan and W. R. Green, *The Dirac equation in two dimensions: Dispersive estimates and classification of threshold obstructions*, arXiv:1606.00871 (2016).

**[Goer08]** M. O. Goerbig, J.-N. Fuchs, G. Montambaux, and F. Piéchon, *Tilted anisotropic Dirac cones in quinoid-type graphene and $\alpha$-(BEDT-TTF)$_2$I$_3$*, Phys. Rev. B **78** (2008), 045415, doi:10.1103/PhysRevB.78.045415.

**[Kob07]** A. Kobayashi, S. Katayama, Y. Suzumura, and H. Fukuyama, *Massless Fermions in Organic Conductor*, J. Phys. Soc. Jpn. **76** (2007), 034711, doi:10.1143/JPSJ.76.034711.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Phys. **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.

**[Zel15]** L. Zelenko, *Virtual bound levels in a gap of the essential spectrum of the Schroedinger operator with a weakly perturbed periodic potential*, arXiv:1505.07381 (2015).
