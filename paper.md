---
title: "Joint Type-I to Type-II Lifshitz scaling limit and one-dimensional nonlocal counting operator for two-dimensional massive tilted Dirac fermions"
author: "Michaël Perreault"
description: "We prove that in the joint Type-I to Type-II Lifshitz scaling limit t -> 1^- along v = g s^2 (s = sqrt(1 - t^2)), the scaled Birman-Schwinger operator of a two-dimensional massive tilted Dirac fermion converges in operator norm at rate O(s log(2/s)) to a one-dimensional nonlocal counting operator T_z governing the exact gap-state count."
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
header_title: "Tilted 2D Dirac Lifshitz limit"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We analyze the discrete gap spectrum of the two-dimensional massive tilted Dirac operator $H(t, v) = t(-i\partial_x)I + (-i\partial_x)\sigma_x + (-i\partial_y)\sigma_y + D\sigma_z - v U(x,y)I$ on $L^2(\mathbb{R}^2; \mathbb{C}^2)$ with $D > 0$, $|t| < 1$, $s := \sqrt{1 - t^2} \in (0, 1]$, and bounded rapidly decaying potential $U \ge 0$ whose transverse integral $W(x) = \int_{\mathbb{R}} U(x,y)\,dy$ is positive on an interval. In the joint Type-I to Type-II Lifshitz scaling limit $t \to 1^-$ ($s \to 0^+$) along $v = g s^2$ ($g > 0$ fixed), the band minimum $k_x^* = -t D / s \to -\infty$ escapes to infinity and the gap $(-D s, D s)$ collapses, yet the unitary momentum-boosted Birman-Schwinger operator $s^2 K_E$ at $E = D s - s^3 z$ ($z > 0$) converges in operator norm at rate $O(s \log(2/s))$ to the rank-one-spin compression $T_z \otimes P_-$, where $T_z := D \sqrt{W} (p_x^2 + 2 D z)^{-1/2} \sqrt{W}$ on $L^2(\mathbb{R})$ and $P_- = \frac{1}{2}(I - \sigma_x)$ (with $P_+$ for $t \to -1^+$). Whenever $1/g \notin \sigma(T_z)$, the number of eigenvalues of $H(t, g s^2)$ in $[0, D s - s^3 z)$ equals $n_>(1/g, T_z)$ for all sufficiently small $s > 0$, while $(-D s, 0]$ remains eigenvalue-free. For $D = 1$ and $U = \mathbf{1}_{[0,1]^2}$, Dirichlet-Neumann bracketing yields $((j\pi)^2 + 2z)^{-1/2} \le \lambda_j(T_z) \le (((j-1)\pi)^2 + 2z)^{-1/2}$, proving $2$ to $3$ states deeper than $s^3$ at $g = 7, z = 1$ and, via uniform logarithmic subtraction, exactly $1$ bound state in the entire gap $(-s, s)$ at $g = 2$ for small $s > 0$. Seven core theorems are formalized in Lean 4 and paired with a zero-libm C99 certifier and pure-Python checks.

**Keywords.** tilted Dirac operator, Lifshitz transition, Birman-Schwinger principle, nonlocal counting operator, spectral asymptotics, Dirichlet-Neumann bracketing, Lean 4 formalization.

**MSC 2020.** 35P20, 81Q10, 47A55, 47G10.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25840103](https://doi.org/10.5281/zenodo.25840103). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Two-dimensional massive tilted Dirac operators arise in strained honeycomb lattices, organic conductors such as $\alpha$-(BEDT-TTF)$_2$I$_3$, and anisotropic Dirac semimetals, where a tilt velocity $t \in \mathbb{R}$ skews the conical dispersion along a distinguished axis [Kob07, Goer08]. On $L^2(\mathbb{R}^2; \mathbb{C}^2)$, we study the self-adjoint Hamiltonian
$$H(t, v) = H_0(t) - v U(x, y) I, \qquad H_0(t) := t (-i\partial_x) I + (-i\partial_x) \sigma_x + (-i\partial_y) \sigma_y + D \sigma_z,$$
where $D > 0$ is the mass gap parameter, $\sigma_x, \sigma_y, \sigma_z$ are the Pauli matrices, $|t| < 1$ is the subcritical (Type-I) tilt parameter, $s := \sqrt{1 - t^2} \in (0, 1]$ measures proximity to the Type-I to Type-II Lifshitz transition at $|t| = 1$, and $v > 0$ couples an attractive scalar potential $U \ge 0$. In Fourier variables $(k_x, k_y) \in \mathbb{R}^2$, the free symbol $H_0(k_x, k_y)$ has energy branches $\lambda_\pm(k_x, k_y) = t k_x \pm \sqrt{k_x^2 + k_y^2 + D^2}$. For $|t| < 1$, the upper branch attains its global minimum $D s$ at $(k_x^*, 0) = (-t D / s, 0)$ and the lower branch attains its global maximum $-D s$ at $(+t D / s, 0)$, so the essential spectrum of $H_0(t)$ is $(-\infty, -D s] \cup [D s, +\infty)$ with open spectral gap $(-D s, D s)$.

At fixed tilt $|t| < 1$ in the weak-coupling regime $v \to 0^+$, the massive tilted Dirac operator shares a two-dimensional logarithmic binding mechanism analogous to Simon's planar Schrödinger theorem [Sim76], in which a single bound state detaches from $+D s$ with exponentially small binding energy $D s - E \sim c_0 \exp(-1 / (c(t) v))$ determined by the quadratic dispersion curvature at $(k_x^*, 0)$. Related fixed-dispersion threshold and gap-edge problems have been studied for periodic Schrödinger operators by Zelenko [Zel15] and for untilted planar Dirac operators by Erdoğan and Green [EG16]. A dated literature search conducted on 30 December 2026 across Crossref, Zenodo, GitHub, Hexagon, partial arXiv queries (narrow query completed; parent query timed out), and the static Lean Zulip archive through 25 October 2026 (with OpenAlex returning HTTP 429 rate-limit errors, and Google Scholar, MathSciNet, and zbMATH not separately searched) found no prior theorem establishing the joint Type-I to Type-II Lifshitz scaling limit $t \to 1^-$ at $v = g s^2$ or deriving the surviving one-dimensional nonlocal counting operator.

The present paper investigates the singular joint scaling regime $t \to 1^-$ ($s \to 0^+$) along the critical parabolic curve $v = g s^2$ with $g > 0$ held fixed. As $s \to 0^+$, three phenomena compete simultaneously: the spectral gap $(-D s, D s)$ shrinks linearly to $\{0\}$, the band minimum $k_x^* = -t D / s$ escapes to $-\infty$, and the dispersion curvature $\partial_{k_x}^2 \lambda_+(k_x^*, 0) = s^3 / D$ softens cubically along $k_x$ while remaining $O(s)$ along $k_y$. Because of this anisotropic softening, an $O(s^2)$ well depth probes the $O(s^3)$ longitudinal binding scale $E = D s - s^3 z$ ($z > 0$) and collapses the transverse $y$-direction onto a normalized fiber vector while leaving an entire nonlocal pseudodifferential operator along $x$.

To state the hypotheses cleanly, let $U : \mathbb{R}^2 \to [0, \infty)$ be measurable, bounded ($0 \le U(x, y) \le \|U\|_\infty < \infty$), and satisfy the decay bound
$$U(x, y) \le M_0 (1 + |x| + |y|)^{-2\alpha} \qquad \text{for some } M_0 > 0,\ \alpha > 2,$$
which covers every bounded compactly supported potential as well as Gaussians and exponentially decaying wells. Define the transverse integral $W(x) := \int_{\mathbb{R}} U(x, y)\,dy$ and assume that $W$ is strictly positive on a nondegenerate interval $I_0 \subset \mathbb{R}$. On $\{x \in \mathbb{R} : W(x) > 0\}$, the normalized transverse profile $\phi_x(y) := \sqrt{U(x, y) / W(x)}$ satisfies $\|\phi_x\|_{L^2(\mathbb{R})} = 1$ and defines an isometric embedding
$$J : L^2(\{W > 0\}) \to L^2(\mathbb{R}^2), \qquad (J f)(x, y) := f(x) \phi_x(y).$$
For every $z > 0$, define the compact self-adjoint one-dimensional counting operator on $L^2(\mathbb{R})$ by
$$T_z := D \sqrt{W} \, (p_x^2 + 2 D z)^{-1/2} \, \sqrt{W}, \qquad p_x = -i \partial_x,$$
whose integral kernel is $T_z(x, x') = \frac{D}{\pi} \sqrt{W(x) W(x')}\, K_0(\sqrt{2 D z} |x - x'|)$, where $K_0$ is the modified Bessel function of the second kind of order zero. Notice the factor $D / \pi$ rather than $D / (2\pi)$: in the limit $t \to 1^-$, the spin matrix $D(I - t \sigma_x)$ converges to $D(I - \sigma_x) = 2 D P_-$, where $P_\pm := \frac{1}{2}(I \pm \sigma_x)$ are the orthogonal rank-one projections onto $(1, \pm 1)^T / \sqrt{2}$, and the factor $2$ combines with the two-dimensional scalar Green's-kernel normalization $1/(2\pi)$ to yield $1/\pi$. Let $K_E := \sqrt{U} (H_0(t) - E)^{-1} \sqrt{U}$ denote the Birman-Schwinger operator for $E \in (-D s, D s)$, and let $M_\beta$ denote the unitary momentum-boost operator $(M_\beta \psi)(x, y) := e^{i \beta x} \psi(x, y)$.

```{=latex}
\begin{theorem}[Scaled operator norm convergence in the Lifshitz limit]\label{thm.norm}
Let $D > 0$, $z > 0$, and let $U \ge 0$ satisfy the boundedness, decay ($\alpha > 2$), and transverse positivity hypotheses above. For $s = \sqrt{1 - t^2} \in (0, 1]$ with $s^2 z < D$, set $E = D s - s^3 z$ and $\beta = -t E / s^2$. Then $s^2 K_E$ is compact and self-adjoint on $L^2(\mathbb{R}^2; \mathbb{C}^2)$, and as $t \to 1^-$ ($s \to 0^+$),
\[\big\| s^2 M_\beta^* K_E M_\beta - (J T_z J^*) \otimes P_- \big\|_{\mathrm{op}} = O\big(s \log(2/s)\big),\]
where $J T_z J^*$ is extended by zero on $L^2(\{W = 0\} \times \mathbb{R})$ (so its nonzero spectrum coincides with that of $T_z$ including multiplicity). For $t \to -1^+$ ($s \to 0^+$), the identical norm convergence holds with $P_-$ replaced by $P_+$.
\end{theorem}
```

<!-- statement
id: thm-norm
label: PROVED
certificate: [results/verify_output.txt, results/c99_cert.txt]
-->

Because $s^2 M_\beta^* K_E M_\beta$ converges in operator norm while $K_E$ increases strictly on nonzero discrete spectral branches across $(-D s, D s)$ and vanishes relative to $s^{-2}$ at $E = 0$, Theorem 1.1 yields an exact asymptotic counting law for discrete eigenvalues deeper than $D s - s^3 z$ whenever $1/g$ avoids the spectrum of $T_z$. For any compact self-adjoint operator $A$ and threshold $\tau > 0$, let $n_>(\tau, A)$ denote the number of eigenvalues of $A$ strictly exceeding $\tau$, counted with multiplicity.

```{=latex}
\begin{theorem}[Exact gap-state counting law and lower-gap exclusion]\label{thm.count}
Under the hypotheses of Theorem~\ref{thm.norm}, fix $g > 0$ and $z > 0$ such that $1/g \notin \sigma(T_z)$. For all sufficiently small $s > 0$ (and either sign of $t = \pm \sqrt{1 - s^2}$):
\begin{enumerate}[label=(\arabic*)]
\item The operator $H(t, g s^2)$ has no discrete eigenvalues in $(-D s, 0]$.
\item The number of discrete eigenvalues of $H(t, g s^2)$ in $[0, D s - s^3 z)$, counted with multiplicity, equals $n_>(1/g, T_z)$.
\end{enumerate}
In particular, since $W > 0$ on a nondegenerate interval implies $\mathrm{rank}(T_z) = \infty$ with strictly positive eigenvalues tending to $0$, choosing $g$ arbitrarily large produces arbitrarily many discrete bound states in $[0, D s - s^3 z)$ as $s \to 0^+$.
\end{theorem}
```

<!-- statement
id: thm-count
label: PROVED
certificate: [results/verify_output.txt]
-->

Specializing to the indicator potential of the unit square yields explicit two-sided eigenvalue enclosures for $T_z$ at every index $j \ge 1$ and $z > 0$, from which we deduce both a multi-state window at $g = 7$ and an exact single-state theorem covering the entire shrinking gap $(-s, s)$ at $g = 2$.

```{=latex}
\begin{theorem}[Unit-square bracketing and exact single-state regime]\label{thm.unitsq}
Let $D = 1$ and $U(x, y) = \mathbf{1}_{[0, 1]^2}(x, y)$. Then for every $z > 0$ and every $j \ge 1$, the $j$-th largest eigenvalue $\lambda_j(T_z)$ of $T_z$ satisfies
\[\big((j\pi)^2 + 2 z\big)^{-1/2} \le \lambda_j(T_z) \le \big(((j - 1)\pi)^2 + 2 z\big)^{-1/2}.\]
Consequently, for all sufficiently small $s > 0$:
\begin{enumerate}[label=(\arabic*)]
\item At $g = 7$ and $z = 1$, $H(t, 7 s^2)$ possesses at least $2$ and at most $3$ discrete eigenvalues in $[0, s - s^3)$ (counting multiplicity).
\item At $g = 2$, $H(t, 2 s^2)$ possesses exactly $1$ discrete eigenvalue (simple, multiplicity $1$) in the entire spectral gap $(-s, s)$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-unitsq
label: PROVED
certificate: [results/verify_output.txt, results/c99_cert.txt]
-->

Figure 1 illustrates both the physical origin of the Lifshitz scaling limit and the numerical convergence established in Theorem 1.1. Panel (a) shows how increasing $t \to 1^-$ drives the upper band minimum $(k_x^*, D s)$ toward $-\infty$ while collapsing the gap $(-s, s)$, and panel (b) tracks the scaled two-dimensional Birman-Schwinger eigenvalues $s^2 \mu_j(K_E)$ converging monotonically to $\lambda_j(T_1)$ for the Gaussian potential $U(x, y) = e^{-x^2 - y^2}$.

![Tilted Dirac dispersion collapse and joint Lifshitz convergence to the one-dimensional counting operator. Panel (a) plots the positive and negative free dispersion branches $E_\pm(k_x, 0) = t k_x \pm \sqrt{k_x^2 + 1}$ at $D = 1$ for $t \in \{0, 0.6, 0.88, 0.96\}$ alongside the $t = 1$ Type-II limit, marking each escaping band minimum $(k_x^*, s)$ with a filled dot. Panel (b) plots the top three scaled Birman-Schwinger eigenvalues $s^2 \mu_j(K_E)$ at $E = s - s^3$ ($z = 1$) for $U(x,y) = e^{-x^2 - y^2}$ over $s \in \lbrack 0.005, 0.40 \rbrack$, converging monotonically to the horizontal dashed eigenvalues $\lambda_1(T_1) = 0.857$, $\lambda_2(T_1) = 0.474$, and $\lambda_3(T_1) = 0.326$.](figures/fig1_dispersion_and_lifshitz_convergence.pdf)

<!-- audio-description
Two-panel scientific plot. Panel (a) shows free tilted Dirac dispersion curves E_+(k_x, 0) and E_-(k_x, 0) at D = 1 for tilts t = 0, 0.6, 0.88, 0.96 approaching the Type-II line t = 1, with filled dots marking the escaping upper-band minima (k_x^*, s). Panel (b) plots the top three scaled Birman-Schwinger eigenvalues s^2 mu_j(K_E) for U(x, y) = exp(-x^2 - y^2) at D = 1, z = 1 across s from 0.40 down to 0.005, approaching the horizontal dashed counting-operator limits 0.857, 0.474, and 0.326.
-->

The remainder of the paper is organized as follows. Section 2 derives the shifted Birman-Schwinger representation and proves Theorem 1.1 via exact Fourier inversion, Schur estimates, and box decomposition. Section 3 proves Theorem 1.2 by combining Kato-Seiler-Simon compactness, resolvent monotonicity, and lower-gap norm bounds. Section 4 proves Theorem 1.3, including the uniform logarithmic subtraction needed to exclude a shallow second state at $g = 2$. Section 5 summarizes the Lean 4 formalization and zero-libm C99 certification, and Section 6 gives concluding remarks on scope.

# Shifted Birman-Schwinger kernel and norm convergence {#sec.norm}

To analyze $K_E = \sqrt{U}(H_0(t) - E)^{-1}\sqrt{U}$ as $s \to 0^+$, we remove the escaping band center $k_x^* \approx -t E / s^2$ by conjugating with the unitary momentum boost $M_\beta$, where $(M_\beta \psi)(x, y) = e^{i \beta x}\psi(x, y)$ and $\beta := -t E / s^2$. Because $\sqrt{U}$ commutes with $M_\beta$ and $M_\beta^* (-i \partial_x) M_\beta = -i\partial_x + \beta$, the shifted momentum operator $q := -i\partial_x$ satisfies $k_x = q - t E / s^2$ in Fourier space.

```{=latex}
\begin{lemma}[Completed square and shifted resolvent symbol]\label{lem.sq}
For all $t \in (-1, 1)$, $s = \sqrt{1 - t^2} > 0$, $D > 0$, $E \in (-D s, D s)$, and $(q, k_y) \in \mathbb{R}^2$ with $k_x = q - t E / s^2$,
\[(t k_x - E)^2 - (k_x^2 + k_y^2 + D^2) = -\left( s^2 q^2 + k_y^2 + D^2 - \frac{E^2}{s^2} \right) < 0.\]
Consequently, in $(q, k_y)$ Fourier variables, the shifted free resolvent $M_\beta^* (H_0(t) - E)^{-1} M_\beta$ has matrix symbol
\[G_E(q, k_y) = \frac{\frac{E}{s^2}(I - t\sigma_x) + D\sigma_z + q(\sigma_x - t I) + k_y \sigma_y}{s^2 q^2 + k_y^2 + D^2 - E^2/s^2},\]
where the constant numerator matrix $M(s, E) := \frac{E}{s^2}(I - t\sigma_x) + D\sigma_z$ satisfies $\det M(s, E) = \frac{E^2}{s^2} - D^2 < 0$.
\end{lemma}
```

<!-- statement
id: lem-sq
label: PROVED
certificate: [results/verify_output.txt, results/c99_cert.txt]
-->

*Proof of Lemma~\ref{lem.sq}.* Expanding $(t k_x - E)^2 - (k_x^2 + k_y^2 + D^2) = -(1 - t^2)k_x^2 - 2 t E k_x + E^2 - k_y^2 - D^2$ and using $1 - t^2 = s^2$ yields $-s^2(k_x + t E/s^2)^2 - k_y^2 - D^2 + E^2(1 + t^2/s^2) = -(s^2 q^2 + k_y^2 + D^2 - E^2/s^2)$, which is strictly negative for $|E| < D s$. Since $H_0(k_x, k_y) - E I = (t k_x - E)I + k_x\sigma_x + k_y\sigma_y + D\sigma_z$, multiplying by $(t k_x - E)I - (k_x\sigma_x + k_y\sigma_y + D\sigma_z)$ and dividing by the negative scalar denominator gives numerator $(E - t k_x)I + k_x\sigma_x + k_y\sigma_y + D\sigma_z$. Substituting $k_x = q - t E / s^2$ gives $E - t k_x = E(1 + t^2/s^2) - t q = E/s^2 - t q$, yielding $G_E(q, k_y)$. Finally, $\det M(s, E) = (E/s^2)^2 - D^2 - (t E / s^2)^2 = (E/s^2)^2(1 - t^2) - D^2 = E^2/s^2 - D^2 < 0$. Both the completed-square identity and the determinant identity are verified symbolically in `code/verify.py` and formalized in Lean 4 (`tilted_completed_square`, `const_spin_matrix_det`, `const_spin_matrix_det_neg`). $\square$

Setting $E = D s - s^3 z$ with $s^2 z < D$, the denominator mass term becomes
$$D^2 - \frac{E^2}{s^2} = D^2 - (D - s^2 z)^2 = s^2 \tilde{h}^2, \qquad \tilde{h} := \sqrt{2 D z - s^2 z^2} > 0,$$
and the denominator factors as $s^2 q^2 + k_y^2 + s^2 \tilde{h}^2$. Changing variables $\tilde{k}_y = k_y / s$ in the two-dimensional inverse Fourier transform gives the exact scalar Green's kernel
$$\frac{1}{(2\pi)^2} \iint_{\mathbb{R}^2} \frac{e^{i(q\,\Delta x + k_y\,\Delta y)}}{s^2 q^2 + k_y^2 + s^2 \tilde{h}^2}\,dq\,dk_y = \frac{1}{(2\pi)^2 s} \iint_{\mathbb{R}^2} \frac{e^{i(q\,\Delta x + \tilde{k}_y (s\,\Delta y))}}{q^2 + \tilde{k}_y^2 + \tilde{h}^2}\,dq\,d\tilde{k}_y = \frac{1}{2\pi s} K_0(\tilde{h} R),$$
where $\Delta x := x - x'$, $\Delta y := y - y'$, and $R := \sqrt{\Delta x^2 + s^2 \Delta y^2}$. Multiplying by $s^2$ decomposes $s^2 M_\beta^* K_E M_\beta = A_0(s) + A_1(s) + A_2(s)$ into three integral operators with kernels weighted on both sides by $\sqrt{U(x,y)}$ and $\sqrt{U(x',y')}$:
$$A_0(s; x, y; x', y') := \sqrt{U(x, y) U(x', y')} \, \frac{D - s^2 z}{2\pi} (I - t \sigma_x) K_0(\tilde{h} R),$$
$$A_1(s; x, y; x', y') := \sqrt{U(x, y) U(x', y')} \, \frac{s D}{2\pi} \sigma_z K_0(\tilde{h} R),$$
and the derivative kernel $A_2(s)$ corresponding to $q(\sigma_x - t I) + k_y \sigma_y$:
$$A_2(s; x, y; x', y') := \sqrt{U(x, y) U(x', y')} \, \frac{i s \tilde{h}}{2\pi} K_1(\tilde{h} R) \left( \frac{\Delta x}{R} (\sigma_x - t I) + \frac{s^2 \Delta y}{R} \sigma_y \right).$$

```{=latex}
\begin{lemma}[Kernel error bounds in operator norm]\label{lem.schur}
Under the decay hypothesis $0 \le U(x, y) \le M_0(1 + |x| + |y|)^{-2\alpha}$ with $\alpha > 2$, let $A_{\lim}$ be the operator on $L^2(\mathbb{R}^2; \mathbb{C}^2)$ with kernel $\sqrt{U(x,y)U(x',y')} \frac{D}{\pi} K_0(\sqrt{2 D z}|x - x'|) P_-$. Then as $s \to 0^+$ ($t \to 1^-$),
\[\|A_0(s) - A_{\lim}\|_{\mathrm{op}} = O(s), \qquad \|A_1(s)\|_{\mathrm{op}} = O(s), \qquad \|A_2(s)\|_{\mathrm{op}} = O(s \log(2/s)).\]
The same bounds hold as $t \to -1^+$ with $P_-$ replaced by $P_+$.
\end{lemma}
```

<!-- statement
id: lem-schur
label: PROVED
certificate: [results/verify_output.txt]
-->

*Proof of Lemma~\ref{lem.schur}.* We bound each piece separately. First, for $A_1(s)$, using $\mathrm{tr}(\sigma_z^* \sigma_z) = 2$ and $R \ge |\Delta x|$ (so $K_0(\tilde{h} R) \le K_0(\tilde{h}|\Delta x|)$), together with $W \in L^1(\mathbb{R}) \cap L^\infty(\mathbb{R})$ (as $\alpha > 2$ gives $\sup_x \int_{\mathbb{R}} (1+|x|+|y|)^{-2\alpha}\,dy < \infty$ and $U \in L^1(\mathbb{R}^2)$) and $K_0(\tilde{h}|\cdot|) \in L^2(\mathbb{R})$, Young's inequality yields
$$\|A_1(s)\|_{\mathrm{HS}}^2 \le 2\left(\frac{s D}{2\pi}\right)^2 \iint_{\mathbb{R}^2} W(x) W(x') K_0(\tilde{h}|x - x'|)^2\,dx\,dx' \le 2\left(\frac{s D}{2\pi}\right)^2 \|W\|_{L^1} \|W\|_{L^\infty} \|K_0(\tilde{h}|\cdot|)\|_{L^2}^2 = O(s^2),$$
so $\|A_1(s)\|_{\mathrm{op}} \le \|A_1(s)\|_{\mathrm{HS}} = O(s)$.

Second, for $A_2(s)$, use $|\Delta x|/R \le 1$, $|s\,\Delta y|/R \le 1$, $\|\sigma_x - t I\| \le 2$, $\|\sigma_y\| = 1$, and $u K_1(u) \le 1$ for all $u > 0$ (from $K_1(u) = \int_0^\infty e^{-u \cosh \theta}\cosh\theta\,d\theta$ and integrating by parts or differentiating $u K_1(u)$). Thus every matrix entry of $A_2(s)$ is bounded in modulus by $\frac{3 s}{2\pi R} \sqrt{U(x,y)U(x',y')}$. Partition $\mathbb{R}^2 = \bigsqcup_{n \in \mathbb{Z}^2} Q_n$ into unit squares $Q_n = [n_1, n_1 + 1) \times [n_2, n_2 + 1)$ and set $u_n := \sup_{Q_n} \sqrt{U} \le M_0^{1/2}(1 + (|n_1|-1)_+ + (|n_2|-1)_+)^{-\alpha}$. Since $\alpha > 2$, $\sum_{n \in \mathbb{Z}^2} u_n < \infty$. On any pair $Q_m \times Q_n$, changing variables $u = x' - x$ and $v = s(y' - y)$ gives $s\,dx'\,dy' = du\,dv$ over a translated rectangle $R_{m,n}(x, y)$ of widths $1 \times s$ (hence contained in a shifted box of size $2 \times 2s$ uniformly in $(x, y) \in Q_m$). Because $(u, v) \mapsto (u^2 + v^2)^{-1/2}$ is even and decreasing in $|u|$ and $|v|$, symmetric rearrangement (centering each coordinate interval at zero and enlarging to $[-2, 2] \times [-2 s, 2 s]$) strictly majorizes the integral. Integrating first in $u$ gives $\int_{-2}^{2} (u^2 + v^2)^{-1/2}\,du = 2\,\mathrm{arsinh}(2/|v|) \le 2\log(6/|v|)$ for $|v| \le 2 s \le 2$, and integrating over $|v| \le 2 s$ yields $\int_{-2s}^{2s} 2\log(6/|v|)\,dv = 8 s(1 + \log(3/s)) = O(s\log(2/s))$. By the Schur test on each block $\mathbf{1}_{Q_m} A_2(s) \mathbf{1}_{Q_n}$ and triangle inequality over $m, n \in \mathbb{Z}^2$,
$$\|A_2(s)\|_{\mathrm{op}} \le \sum_{m, n \in \mathbb{Z}^2} \|\mathbf{1}_{Q_m} A_2(s) \mathbf{1}_{Q_n}\|_{\mathrm{op}} \le C s \log(2/s) \left(\sum_{n \in \mathbb{Z}^2} u_n\right)^2 = O(s \log(2/s)).$$

Third, for $A_0(s) - A_{\lim}$, note that $1 - t = s^2 / (1 + t) \le s^2$ (for $t \ge 0$), so $\frac{D - s^2 z}{2\pi}(I - t\sigma_x) - \frac{D}{\pi} P_- = O(s^2)$ in $2 \times 2$ matrix norm. Similarly $|\tilde{h} - \sqrt{2 D z}| = O(s^2)$ and $|\partial_h K_0(h|x - x'|)| = |x - x'| K_1(h|x - x'|) \le h^{-1}$, giving an $O(s^2)$ Hilbert-Schmidt error when replacing $\tilde{h}$ by $\sqrt{2 D z}$ in $K_0(\tilde{h}|\Delta x|)$. It remains to bound the kernel difference $\Delta_K := \sqrt{U(x,y)U(x',y')} (K_0(\tilde{h}|\Delta x|) - K_0(\tilde{h} R))$. Using $0 \le K_0(a) - K_0(b) = \int_a^b K_1(u)\,du \le \int_a^b u^{-1}\,du = \log(b/a)$ for $0 < a \le b$, we obtain for every fixed $y, y'$:
$$\int_{\mathbb{R}} \big(K_0(\tilde{h}|\Delta x|) - K_0(\tilde{h} R)\big)\,dx' \le \int_{\mathbb{R}} \frac{1}{2}\log\left(1 + \frac{s^2 \Delta y^2}{\Delta x^2}\right) dx' = s |\Delta y| \int_0^\infty \log(1 + w^{-2})\,dw = \pi s |\Delta y|,$$
verified numerically to 25 digits in `code/verify.py`. Because $\sup_{x,y} \sqrt{U(x,y)}(1 + |y|) < \infty$ and $\int_{\mathbb{R}} (1 + |y'|)\sup_{x'}\sqrt{U(x',y')}\,dy' < \infty$ when $\alpha > 2$, the Schur test implies $\|A_0(s) - A_{\lim}\|_{\mathrm{op}} = O(s)$. The case $t \to -1^+$ ($s \to 0^+$) follows by repeating the identical expansion with $1 - |t| = s^2/(1 + |t|) = O(s^2)$ and $(I - t \sigma_x) \to 2 P_+$; notice that conjugating $H_0(t)$ by $\sigma_z$ flips both $\sigma_x \mapsto -\sigma_x$ and $\sigma_y \mapsto -\sigma_y$ while leaving $t(-i\partial_x)I + D\sigma_z$ unchanged. $\square$

*Proof of Theorem~\ref{thm.norm}.* Combining Lemma 2.1 and Lemma 2.2 yields $\|s^2 M_\beta^* K_E M_\beta - A_{\lim}\|_{\mathrm{op}} = O(s \log(2/s))$. Factoring $\sqrt{U(x, y)} = \sqrt{W(x)} \phi_x(y)$ on $\{W > 0\}$ gives $\int_{\mathbb{R}} \phi_x(y) \psi(x, y)\,dy = (J^* \psi)(x)$, so the spatial part of $A_{\lim}$ is $J (\sqrt{W} \mathcal{K}_z \sqrt{W}) J^*$, where $\mathcal{K}_z$ has kernel $\frac{D}{\pi} K_0(\sqrt{2 D z}|x - x'|)$. Since $\frac{1}{2\pi}\int_{\mathbb{R}} e^{i q x} (q^2 + 2 D z)^{-1/2}\,dq = \frac{1}{\pi} K_0(\sqrt{2 D z}|x|)$, Fourier inversion identifies $\mathcal{K}_z = D(p_x^2 + 2 D z)^{-1/2}$, hence $A_{\lim} = (J T_z J^*) \otimes P_-$ (and $P_+$ as $t \to -1^+$). Compactness of $K_E$ is proved in Section 3. $\square$

Table 1 confirms consistency with Theorem 1.1 numerically in a shifted Gauss-Hermite basis for both the symmetric Gaussian potential $U(x, y) = e^{-x^2 - y^2}$ ($W(x) = \sqrt{\pi} e^{-x^2}$, checked at both tilt signs $t = \pm \sqrt{1 - s^2}$ with identical eigenvalues) and the strictly asymmetric potential $U(x, y) = e^{-x^2 - y^2}(1 + 0.4\tanh(x - 0.2) + 0.25\sin(y + 0.3))^2$ at $D = 1, z = 1, t = +\sqrt{1 - s^2}$ (`code/verify.py`).

| Potential | $s$ | $s^2 \mu_1(K_E)$ | $s^2 \mu_2(K_E)$ | $s^2 \mu_3(K_E)$ | Max error vs $T_1$ |
|:---|---:|---:|---:|---:|---:|
| Gaussian | 0.400 | 0.565154 | 0.301900 | 0.168548 | 0.29143 |
| Gaussian | 0.200 | 0.678694 | 0.360359 | 0.214354 | 0.17789 |
| Gaussian | 0.100 | 0.755269 | 0.402795 | 0.252999 | 0.10132 |
| Gaussian | 0.050 | 0.802317 | 0.432304 | 0.280679 | 0.05427 |
| Gaussian | 0.020 | 0.834703 | 0.455409 | 0.302147 | 0.02390 |
| Gaussian | 0.010 | 0.846375 | 0.464489 | 0.310419 | 0.01563 |
| Gaussian | 0.005 | 0.852399 | 0.469354 | 0.314796 | 0.01125 |
| Gaussian $T_1$ | limit | 0.856585 | 0.473567 | 0.326048 | 0.00000 |
| Asymmetric | 0.200 | 0.749167 | 0.385292 | 0.217958 | 0.18786 |
| Asymmetric | 0.050 | 0.879659 | 0.460286 | 0.292395 | 0.05737 |
| Asymmetric | 0.005 | 0.932600 | 0.498574 | 0.328462 | 0.01803 |
| Asymmetric $T_1$ | limit | 0.937027 | 0.505103 | 0.346488 | 0.00000 |

: Convergence of the top three scaled Birman-Schwinger eigenvalues $s^2 \mu_j(K_E)$ at $D = 1, z = 1$ ($E = s - s^3$) to the one-dimensional counting operator $T_1$ (`code/verify.py`).

Across the sampled values of $s \in [0.005, 0.400]$ in Table 1, the normalized discrepancy $\max_{j=1,2,3} |s^2 \mu_j(K_E) - \lambda_j(T_1)| / (s \log(2/s))$ stays between $0.260$ and $0.453$ for the Gaussian potential (and between $0.311$ and $0.602$ for the asymmetric potential), consistent with the $O(s \log(2/s))$ operator-norm rate of Theorem 1.1.

# Gap-state counting law and lower-gap exclusion {#sec.count}

We now connect the norm limit of Theorem 1.1 to the exact count of discrete eigenvalues of $H(t, g s^2)$ inside the collapsing spectral gap $(-D s, D s)$.

*Proof of Theorem~\ref{thm.count}.* First, for any fixed $s \in (0, 1]$ and $E \in (-D s, D s)$, the symbol of $H_0(t) - E I$ satisfies $|H_0(k_x, k_y) - E I| \ge c_{s,E}(1 + |k|)$ for a positive constant $c_{s,E} > 0$, because $|t| < 1$ makes $H_0(t)$ uniformly elliptic and $\mathrm{dist}(E, \sigma(H_0(t))) = D s - |E| > 0$. Since $U$ is bounded and decays with $\alpha > 2$, we have $\sqrt{U} \in L^2(\mathbb{R}^2) \cap L^\infty(\mathbb{R}^2) \subset L^5(\mathbb{R}^2)$ while $(1 + |k|)^{-1/2} \in L^5(\mathbb{R}^2)$. By the Kato-Seiler-Simon Schatten-ideal inequality [Sim05, Theorem 4.1], $\sqrt{U} |H_0(t) - E|^{-1/2} \in \mathcal{S}_5$, so $K_E = (\sqrt{U} |H_0(t) - E|^{-1/2}) \mathrm{sgn}(H_0(t) - E) (|H_0(t) - E|^{-1/2}\sqrt{U})$ belongs to $\mathcal{S}_{5/2}$ and is compact and self-adjoint. Similarly, $U(H_0(t) - i)^{-1}$ is compact, so Weyl's theorem gives $\sigma_{\mathrm{ess}}(H(t, v)) = (-\infty, -D s] \cup [D s, +\infty)$.

Second, for $v = g s^2 > 0$ and any $E \in (-D s, D s)$, the standard Birman-Schwinger bijection $\psi \mapsto \sqrt{U}\psi$ maps $\ker(H(t, v) - E)$ isomorphically onto $\ker(K_E - v^{-1})$, preserving geometric (and by self-adjointness, algebraic) multiplicity. Indeed, if $(H_0(t) - E)\psi = v U \psi$ with $\psi \neq 0$, then $\sqrt{U}\psi \neq 0$ (otherwise $E \in \sigma_p(H_0(t))$, impossible in $(-D s, D s)$) and $K_E(\sqrt{U}\psi) = v^{-1}\sqrt{U}\psi$; conversely, $K_E \phi = v^{-1}\phi$ with $\phi \neq 0$ yields $\psi := v (H_0(t) - E)^{-1}\sqrt{U}\phi \in H^1(\mathbb{R}^2; \mathbb{C}^2)$ with $\sqrt{U}\psi = \phi \neq 0$ and $(H(t, v) - E)\psi = 0$.

Third, we exclude eigenvalues in $(-D s, 0]$. For every $E \in (-D s, 0]$ and every $\lambda \in \mathbb{R} \setminus (-D s, D s)$, the signs of $\lambda$ and $\lambda - E$ coincide, so $\frac{1}{\lambda} - \frac{1}{\lambda - E} = \frac{-E}{\lambda(\lambda - E)} \ge 0$. By the spectral theorem, $(H_0(t))^{-1} - (H_0(t) - E)^{-1} \ge 0$, whence $K_E \le K_0$ in quadratic-form sense for all $E \in (-D s, 0]$. Since $\mathrm{dist}(0, \sigma(H_0(t))) = D s$, we have $\|K_0\|_{\mathrm{op}} \le \|U\|_\infty / (D s)$, so
$$v \|K_0\|_{\mathrm{op}} \le g s^2 \frac{\|U\|_\infty}{D s} = \frac{g \|U\|_\infty}{D} s < 1 \qquad \text{for } 0 < s < \frac{D}{g \|U\|_\infty}.$$
Hence $\sup \sigma(K_E) \le \sup \sigma(K_0) < v^{-1}$ for all $E \in (-D s, 0]$, so $v^{-1} \notin \sigma(K_E)$ and $H(t, g s^2)$ has no eigenvalues in $(-D s, 0]$, proving part (1).

Fourth, consider $E \in [0, E_z(s)]$ with $E_z(s) := D s - s^3 z > 0$. The map $E \mapsto K_E$ is norm-analytic on $(-D s, D s)$ with derivative $\frac{d}{dE} K_E = \sqrt{U}(H_0(t) - E)^{-2}\sqrt{U} \ge 0$. On any nonzero spectral eigenspace $\ker(K_E - \mu)$ with $\mu \neq 0$, $\langle \phi, \frac{d K_E}{dE} \phi \rangle = \|(H_0(t) - E)^{-1}\sqrt{U}\phi\|^2 = 0$ would force $\sqrt{U}\phi = 0$ and hence $\mu\phi = K_E\phi = 0$, a contradiction (while $0 \in \sigma_{\mathrm{ess}}(K_E)$ lies outside the positive discrete spectrum, and the common kernel consists of spinors vanishing almost everywhere on $\{U > 0\}$). Thus every positive eigenvalue branch $\mu_k(E)$ of $K_E$ is strictly increasing in $E$ on $[0, E_z(s)]$, and any threshold $1/v > 0$ can be crossed at most once (upward), independently of whether $1/g \in \sigma(T_z)$. Since $n_>(1/v, K_0) = 0$ for $s < D/(g \|U\|_\infty)$, the total number of eigenvalues of $H(t, v)$ in $[0, E_z(s))$ equals $n_>(1/v, K_{E_z(s)}) = n_>(1/g, s^2 M_\beta^* K_{E_z(s)} M_\beta)$. By Theorem 1.1, $s^2 M_\beta^* K_{E_z(s)} M_\beta \to (J T_z J^*) \otimes P_\eta$ in operator norm (with $P_\eta = P_-$ for $t > 0$ and $P_+$ for $t < 0$). Since $1/g > 0$ and $1/g \notin \sigma(T_z)$, the spectral gap around $1/g$ persists for all sufficiently small $s > 0$, giving $n_>(1/g, s^2 M_\beta^* K_{E_z(s)} M_\beta) = n_>(1/g, T_z)$ and proving part (2). Because $W > 0$ on a nondegenerate interval $I_0$, $T_z$ is strictly positive on $L^2(I_0)$ (since $(p_x^2 + 2 D z)^{-1/2} > 0$), so $T_z$ is compact of infinite rank with strictly positive eigenvalues accumulating at $0$, allowing arbitrarily many gap states for large fixed $g$. $\square$

# Unit-square bracketing and exact single-state regime {#sec.unitsq}

When $D = 1$ and $U = \mathbf{1}_{[0,1]^2}$, we have $W = \mathbf{1}_{[0,1]}$ and $T_z = \mathbf{1}_{(0,1)}(-\Delta_{\mathbb{R}} + 2z)^{-1/2}\mathbf{1}_{(0,1)}$ on $L^2(0, 1)$.

```{=latex}
\begin{lemma}[Dirichlet-Neumann bracketing of $T_z$]\label{lem.bracket}
Let $-\Delta_D$ and $-\Delta_N$ denote the Dirichlet and Neumann Laplacians on $(0, 1)$. Then for every $z > 0$, in the quadratic-form ordering on $L^2(0, 1)$,
\[(-\Delta_D + 2 z)^{-1/2} \le T_z \le (-\Delta_N + 2 z)^{-1/2}.\]
Consequently, for all $j \ge 1$ and $z > 0$, $((j\pi)^2 + 2z)^{-1/2} \le \lambda_j(T_z) \le (((j-1)\pi)^2 + 2z)^{-1/2}$.
\end{lemma}
```

<!-- statement
id: lem-bracket
label: PROVED
certificate: [results/verify_output.txt]
-->

*Proof of Lemma~\ref{lem.bracket}.* For any $a > 0$, substituting $t = a u^2$ gives the integral identity $a^{-1/2} = \frac{1}{\pi}\int_0^\infty t^{-1/2}(a + t)^{-1}\,dt$. Applying the spectral theorem on $L^2(\mathbb{R})$ and compressing to $L^2(0, 1)$ yields
$$T_z = \frac{1}{\pi} \int_0^\infty t^{-1/2} \, \mathbf{1}_{(0,1)} (-\Delta_{\mathbb{R}} + 2 z + t)^{-1} \mathbf{1}_{(0,1)} \, dt.$$
Fix $m^2 = 2 z + t > 0$ and $f \in L^2(0, 1)$, and let $E_0 f \in L^2(\mathbb{R})$ be its zero extension. By quadratic-form duality for any strictly positive self-adjoint operator $A$ with form $\mathfrak{a}$ and form domain $\mathcal{Q}(A)$, $\langle g, A^{-1} g \rangle = \sup_{u \in \mathcal{Q}(A)} (2\mathrm{Re}\langle g, u \rangle - \mathfrak{a}(u, u))$. Since $H_0^1(0, 1) \subset H^1(\mathbb{R})$ under zero extension with identical quadratic form $\int_0^1 (|u'|^2 + m^2|u|^2)\,dx$, restricting the supremum from $H^1(\mathbb{R})$ to $H_0^1(0, 1)$ gives $\langle E_0 f, (-\Delta_{\mathbb{R}} + m^2)^{-1} E_0 f \rangle \ge \langle f, (-\Delta_D + m^2)^{-1} f \rangle$. Conversely, restricting any $u \in H^1(\mathbb{R})$ to $u|_{(0,1)} \in H^1(0, 1)$ preserves $\langle E_0 f, u \rangle = \langle f, u|_{(0,1)} \rangle$ while dropping the nonnegative exterior energy $\int_{\mathbb{R} \setminus (0,1)}(|u'|^2 + m^2|u|^2)\,dx \ge 0$, so taking the supremum over $H^1(0, 1)$ gives $\langle E_0 f, (-\Delta_{\mathbb{R}} + m^2)^{-1} E_0 f \rangle \le \langle f, (-\Delta_N + m^2)^{-1} f \rangle$. Integrating over $t \in (0, \infty)$ against $\frac{1}{\pi} t^{-1/2}\,dt$ proves the operator ordering. Because the eigenvalues of $-\Delta_D$ and $-\Delta_N$ on $(0, 1)$ are $(j\pi)^2$ and $((j-1)\pi)^2$ ($j \ge 1$), Courant-Fischer min-max gives the stated bounds. $\square$

To exclude a second shallow bound state in $(s - s^3, s)$ at $g = 2$ (where $z \to 0^+$ as $E \to s^-$), we combine the constant-mode logarithmic subtraction with an elementary codimension-one intersection bound.

```{=latex}
\begin{lemma}[Codimension-one exclusion]\label{lem.codim1}
Let $\mathcal{H}$ be a real or complex inner product space, let $W \subset \mathcal{H}$ be a subspace of dimension at least $2$, and let $Q : \mathcal{H} \to \mathbb{R}$ satisfy $Q(u) \le c |\langle v, u \rangle|^2 + M \|u\|^2$ for all $u \in \mathcal{H}$, where $v \in \mathcal{H}$ and $c, M \in \mathbb{R}$. Then there exists $u \in W$ with $\|u\| = 1$ and $Q(u) \le M$.
\end{lemma}
```

<!-- statement
id: lem-codim1
label: PROVED
-->

*Proof of Lemma~\ref{lem.codim1}.* Applying complex rank-nullity directly over $\mathbb{C}$ (or real rank-nullity over $\mathbb{R}$ when $\mathcal{H}$ is real), the linear functional $w \mapsto \langle v, w \rangle$ maps $W$ into a one-dimensional scalar space, so its kernel has dimension at least $\dim W - 1 \ge 1$. Choosing a unit vector $u \in W$ with $\langle v, u \rangle = 0$ gives $Q(u) \le M \|u\|^2 = M$. Over $\mathbb{R}$, the real Hilbert-space intersection bound ($\dim_{\mathbb{R}} W \ge 2$) is formalized in Lean 4 as `codim1_rank1_exclusion`. $\square$

*Proof of Theorem~\ref{thm.unitsq}.* Lemma 4.1 establishes the bracketing inequality for all $j \ge 1$ and $z > 0$.

For part (1) ($g = 7, z = 1$), using $3 < \pi < 22/7$, we have $(2\pi)^2 + 2 < 4(22/7)^2 + 2 = (1936 + 98)/49 = 2034/49 < 2401/49 = 49 = 7^2$, so $\lambda_2(T_1) \ge ((2\pi)^2 + 2)^{-1/2} > 1/7$. On the other hand, $(3\pi)^2 + 2 > 9 \cdot 9 + 2 = 83 > 49 = 7^2$, so $\lambda_4(T_1) \le ((3\pi)^2 + 2)^{-1/2} < 1/7$. By Theorem 1.1, for all sufficiently small $s > 0$, $\mu_2(s^2 K_{s - s^3}) > 1/7$ and $\mu_4(s^2 K_{s - s^3}) < 1/7$. Using the unconditional Birman-Schwinger monotonicity and lower-gap zero-crossing bound from the proof of Theorem 1.2 (which holds at $E = s - s^3$ without assuming $1/7 \notin \sigma(T_1)$), $H(t, 7 s^2)$ has at least $2$ and at most $3$ eigenvalues in $[0, s - s^3)$ (exact count $2$ is a numerical prediction from the midpoint estimate $\lambda_3(T_1) \approx 0.134569 < 1/7 = 0.142857$, without a certified error bound on $\lambda_3(T_1)$).

For part (2) ($g = 2$), Theorem 1.2(1) excludes eigenvalues in $(-s, 0]$ for small $s > 0$. To prove at least $1$ eigenvalue in $[0, s)$, test $T_z$ on the unit constant function $u_0 = \mathbf{1}_{[0, 1]}$. Since $K_0(u) = \int_1^\infty e^{-u \tau} (\tau^2 - 1)^{-1/2}\,d\tau \ge \int_1^{1/u} e^{-1}\tau^{-1}\,d\tau = e^{-1}\log(1/u)$ for $u \in (0, 1)$, setting $z_0 = 2^{-21}$ gives $\sqrt{2 z_0}|x - x'| \le 2^{-10} < 1$ on $[0, 1]^2$, whence
$$\lambda_1(T_{z_0}) \ge \langle u_0, T_{z_0} u_0 \rangle \ge \frac{1}{\pi e} \int_0^1 \int_0^1 \log\frac{2^{10}}{|x - x'|}\,dx\,dx' > \frac{20 \log 2}{2\pi e} > \frac{20(2/3)}{2(22/7)(3)} = \frac{280}{396} > \frac{1}{2}.$$
By Theorem 1.1 and Birman-Schwinger monotonicity in $E$, $\mu_1(s^2 K_{s - s^3 z_0}) > 1/2$ for small $s > 0$, producing at least $1$ eigenvalue in $[0, s - s^3 z_0) \subset [0, s)$.

To prove that $H(t, 2 s^2)$ has at most $1$ eigenvalue in $[0, s)$, we bound $\mu_2(s^2 K_E)$ below $1/2$ uniformly across $E \in [0, s)$. On $E \in [0, s - s^3 / 2]$ ($z \ge 1/2$), since $\lambda_2(T_{1/2}) \le (\pi^2 + 1)^{-1/2} < 1/\pi < 1/2$, Theorem 1.1 at $z = 1/2$ gives $\mu_2(s^2 K_{s - s^3/2}) < 1/2$ for small $s > 0$, and monotonicity $K_E \le K_{s - s^3/2}$ yields $\mu_2(s^2 K_E) < 1/2$. On the shallow regime $E \in (s - s^3/2, s)$ ($0 < z < 1/2$), write $\tilde{h} = \sqrt{2z - s^2 z^2} \in (0, 1)$ strictly so that $\log(\tilde{h}^{-1}) > 0$ strictly, and split the constant-matrix part of $s^2 M_\beta^* K_E M_\beta$ on $[0, 1]^2$ by subtracting $\frac{s}{2\pi} (\log \tilde{h}^{-1}) |U_0\rangle\langle U_0| \otimes M(s, E)$, where $U_0 := \mathbf{1}_{[0, 1]^2}$ and $M(s, E) = \frac{E}{s^2}(I - t\sigma_x) + \sigma_z$. Let $\eta := (1, -\mathrm{sgn}(t))^T / \sqrt{2}$ and $P_\eta := |\eta\rangle\langle\eta|$ (equal to $P_-$ for $t > 0$ and $P_+$ for $t < 0$). Because $s M(s, E) = 2 P_\eta + O(s)$ uniformly in $z \in (0, 1/2)$ and $\det M(s, E) = E^2/s^2 - 1 < 0$ by Lemma 2.1, $M(s, E)$ has one positive eigenvalue $\lambda_+(s, z) = \frac{2}{s} + O(s)$ with unit eigenvector $v_+(s, z) = \eta + O(s)$ uniformly in $z \in (0, 1/2)$, and one negative eigenvalue $\lambda_-(s, z) < 0$. Setting $c_+(s, z) := \frac{s}{2\pi}\lambda_+(s, z)\log(\tilde{h}^{-1}) > 0$ and dropping the negative rank-one projection along $U_0 \otimes v_-(s, z)$ (whose coefficient $\frac{s}{2\pi}\lambda_-(s, z)\log(\tilde{h}^{-1}) < 0$ is strictly negative since $\tilde{h} < 1$) only increases the operator, giving
$$s^2 M_\beta^* K_E M_\beta \le c_+(s, z) |U_0 \otimes v_+(s, z)\rangle\langle U_0 \otimes v_+(s, z)| + \mathcal{R}_{\mathrm{sub}}(s, z).$$
In the remainder $\mathcal{R}_{\mathrm{sub}}(s, z)$, the constant-matrix kernel contains $K_0(\tilde{h} R) + \log \tilde{h} = -\log R + \log 2 - \gamma + \Phi(\tilde{h} R)$, where $\Phi(u) := K_0(u) + \log(u/2) + \gamma$ is uniformly continuous on $[0, \sqrt{2}]$ with $\Phi(0) = 0$ (covering $\tilde{h} R \le \sqrt{2}$ near opposite corners of $[0, 1]^2$ as $z \to 1/2^-$). Using $|\log(R/|\Delta x|)| \le \frac{1}{2}\log(1 + |\Delta x|^{-2}) \in L^2([0, 1]^4)$ tending to $0$ almost everywhere as $s \to 0^+$ together with $|\tilde{h} R - \sqrt{2 z}|\Delta x|| = O(s)$ uniformly in $z \in (0, 1/2)$, dominated convergence yields uniform convergence in $L^2([0, 1]^4)$ (hence in Hilbert-Schmidt and operator norm over $z \in (0, 1/2)$) of the subtracted kernel to $B_z \otimes P_\eta$, where $B_z$ is the compact operator on $L^2(0, 1)$ with kernel $\frac{1}{\pi}(K_0(\sqrt{2z}|x - x'|) + \log\sqrt{2z})$ (uniformly bounded in norm over $z \in (0, 1/2)$ by the same $-\log|\Delta x| + \log 2 - \gamma + \Phi(\sqrt{2z}|\Delta x|)$ decomposition). Meanwhile, since $u K_1(u) \le 1$ holds for all $u > 0$, Lemma 2.2 gives $\|A_2(s)\|_{\mathrm{op}} = O(s\log(2/s))$ uniformly in $z \in (0, 1/2)$. For any unit vector $f \in L^2([0, 1]^2; \mathbb{C}^2)$ with $f \perp U_0 \otimes v_+(s, z)$, its transverse-and-spin average $g(x) := \int_0^1 \eta^* f(x, y)\,dy$ satisfies $\|g\|_{L^2(0, 1)} \le 1$ and $|\langle u_0, g \rangle| = |\langle U_0 \otimes (\eta - v_+(s, z)), f \rangle| = O(s)$ uniformly in $z \in (0, 1/2)$. Writing $g = g_0 + \langle u_0, g \rangle u_0$ with $\int_0^1 g_0 = 0$, the uniform operator bound on $B_z$ gives $\langle g, B_z g \rangle = \langle g_0, B_z g_0 \rangle + O(s)$, while on the mean-zero subspace $\{g_0 \in L^2(0, 1) : \int_0^1 g_0 = 0\}$ the constant $\frac{1}{\pi}\log\sqrt{2z}$ drops out identically, leaving $\langle g_0, B_z g_0 \rangle = \langle g_0, T_z g_0 \rangle \le \langle g_0, (-\Delta_N + 2z)^{-1/2} g_0 \rangle \le (\pi^2 + 2z)^{-1/2}\|g_0\|^2 \le \frac{1}{\pi}\|g\|^2$ (allowing $g = 0$). Applying Courant-Fischer min-max and Lemma 4.2 over any two-dimensional subspace $W \subset L^2([0, 1]^2; \mathbb{C}^2)$ yields
$$\mu_2(s^2 K_E) \le \sup_{\substack{f \perp U_0 \otimes v_+(s, z) \\ \|f\| = 1}} \langle f, \mathcal{R}_{\mathrm{sub}}(s, z) f \rangle \le \frac{1}{\pi} + o_s(1) < \frac{1}{2}$$
uniformly for all $E \in (s - s^3/2, s)$ and all sufficiently small $s > 0$. Therefore $\mu_2(s^2 K_E) < 1/2$ across the entire gap $(-s, s)$, so $H(t, 2 s^2)$ has at most one eigenvalue (and hence exactly one simple eigenvalue) in $(-s, s)$. $\square$

Table 2 reports the unit-square counting-operator eigenvalues against the Dirichlet-Neumann brackets of Lemma 4.1 together with two-dimensional unit-square Birman-Schwinger eigenvalues in a shifted Legendre basis using multi-scale Gauss-Legendre momentum panels (`code/verify.py`, with basis/cutoff refinement to $(M_x, M_y, \mathrm{order}, q_{\max}) = (16, 6, 20, 36)$ agreeing within $0.00041$ at $z = 1$ and $z = 0.01$, while the coarse diagnostic $E = 0$ moves by $0.00253$ in the fourth mode within the rigorous norm bound $\|s^2 K_0\|_{\mathrm{op}} \le 0.02$), illustrating the $g = 7, z = 1$ bracket and the $g = 2$ single-state separation across sampled energies $E = 0$, $z = 1$, and $z = 0.01$.

| $z$ | Index $j$ | Dirichlet lower | $\lambda_j(T_z)$ | Neumann upper | $s^2\mu_j$ ($s=0.02$) |
|---:|:---:|---:|---:|---:|---:|
| $E = 0$ (diag.) | 1 | n/a | n/a | n/a | 0.00487 |
| $E = 0$ (diag.) | 2 | n/a | n/a | n/a | 0.00368 |
| $E = 0$ (diag.) | 3 | n/a | n/a | n/a | 0.00237 |
| $E = 0$ (diag.) | 4 | n/a | n/a | n/a | 0.00112 |
| 1.00 | 1 | 0.290256 | 0.449000 | 0.707107 | 0.44270 |
| 1.00 | 2 | 0.155270 | 0.219694 | 0.290256 | 0.21420 |
| 1.00 | 3 | 0.104929 | 0.134569 | 0.155270 | 0.12998 |
| 1.00 | 4 | 0.079078 | 0.095450 | 0.104929 | 0.09181 |
| 1.00 | 5 | 0.063406 | 0.073746 | 0.079078 | n/a |
| 1.00 | 6 | 0.052903 | 0.059947 | 0.063406 | n/a |
| 0.01 | 1 | 0.317988 | 1.141298 | 7.071068 | 1.13471 |
| 0.01 | 2 | 0.159115 | 0.248283 | 0.317988 | 0.24297 |
| 0.01 | 3 | 0.106091 | 0.141890 | 0.159115 | 0.13699 |
| 0.01 | 4 | 0.079572 | 0.097398 | 0.106091 | 0.09416 |
| 0.01 | 5 | 0.063659 | 0.074884 | 0.079572 | n/a |
| 0.01 | 6 | 0.053050 | 0.060410 | 0.063659 | n/a |

: Unit-square eigenvalues $\lambda_j(T_z)$ ($N = 400$ midpoint quadrature with analytic $K_0$ diagonal) bounded by the Dirichlet and Neumann envelopes of Lemma 4.1, compared with two-dimensional unit-square Birman-Schwinger eigenvalues $s^2 \mu_j(K_E)$ at $s = 0.02$ (`code/verify.py`; `n/a` marks modes beyond the top four tracked in the two-dimensional check and unused 1D $T_z$ columns on the $E = 0$ diagnostic rows).

Figure 2 visualizes the two unit-square counting regimes of Theorem 1.3. Panel (a) shows the Dirichlet-Neumann intervals enclosing $\lambda_1(T_1), \dots, \lambda_6(T_1)$ relative to the threshold $1/7$, and panel (b) shows $\lambda_1(T_z)$ rising logarithmically above $1/2$ as $z \to 0^+$ while $\lambda_2(T_z)$ stays uniformly below the Neumann cap $1/\pi < 1/2$.

![Unit-square eigenvalue bracketing and single-state separation. Panel (a) shows the Dirichlet lower bounds $((j\pi)^2 + 2)^{-1/2}$ (downward triangles), Neumann upper bounds $(((j-1)\pi)^2 + 2)^{-1/2}$ (upward triangles), and midpoint $K_0$ eigenvalues $\lambda_j(T_1)$ (orange circles) for $j = 1, \dots, 6$ against the dashed threshold $1/g = 1/7$. Panel (b) plots $\lambda_1(T_z)$ and $\lambda_2(T_z)$ over $z \in \lbrack 10^{-4}, 1 \rbrack$ against the coupling inverse $1/2$ (dashed) and the uniform Neumann cap $1/\pi$ (dotted, shaded below).](figures/fig2_unit_square_bracketing_and_counting.pdf)

<!-- audio-description
Two-panel plot for the unit-square potential. Panel (a) plots the Dirichlet lower bounds, Neumann upper bounds, and midpoint K_0 eigenvalues lambda_j(T_1) for j = 1 through 6 relative to the dashed threshold 1/7. Panel (b) plots lambda_1(T_z) rising logarithmically above the dashed threshold 1/2 as z decreases from 1 to 1e-4 while lambda_2(T_z) stays uniformly below the dotted Neumann cap 1/pi.
-->

These two panels summarize the arithmetic core of Theorem 1.3: at $g = 7, z = 1$ the threshold $1/7 \approx 0.1429$ sits cleanly inside $(\lambda_4(T_1), \lambda_2(T_1))$, whereas at $g = 2$ the uniform Neumann cap $1/\pi \approx 0.3183 < 1/2$ separates the logarithmic ground mode $\lambda_1(T_z)$ from every higher mode across the full shrinking gap.

# Lean 4 formalization and zero-libm C99 verification {#sec.verify}

To eliminate algebraic and arithmetic slips in the structural core of Theorems 1.1 to 1.3, we pair the analytic proofs with a Lean 4 formalization (`lean/TiltedDirac.lean`, with compact statement boundary `lean/Challenge.lean`) and an independent zero-libm C99 integer/rational certifier (`code/certify_tilted_dirac.c`). Table 3 lists all seven Lean 4 declarations verified under Lean 4.36.0 and Mathlib with zero `sorry`, zero custom axioms (checked via `lean/AxiomsCheck.lean` and `lake env leanchecker TiltedDirac`), and standard axioms (`propext`, `Classical.choice`, `Quot.sound`) only.

| Declaration | Role in paper | Result |
|:---|:---|:---:|
| `tilted_completed_square` | Lemma 2.1 momentum-boost denominator identity | Proved |
| `spin_projection_identity` | Rank-one identity for $D(I - \sigma_x)$ and $P_-$ | Proved |
| `const_spin_matrix_det` | Exact determinant of $M(s, E)$ | Proved |
| `const_spin_matrix_det_neg` | Sign $\det M(s, E) < 0$ inside $(-D s, D s)$ | Proved |
| `codim1_rank1_exclusion` | Lemma 4.2 codimension-one intersection bound | Proved |
| `unit_square_g7_count_implication` | Theorem 1.3(1) state-count bracket $2 \le N \le 3$ | Proved |
| `unit_square_g2_count_implication` | Theorem 1.3(2) single-state implication $N = 1$ | Proved |

: Lean 4 declarations proved in `lean/TiltedDirac.lean` and audited against `lean/Challenge.lean`.

The standalone C99 certifier `code/certify_tilted_dirac.c` uses zero `<math.h>` or `libm` calls and verifies exact 128-bit integer cross-products across $900$ rational checks ($10$ primitive Pythagorean triples giving $20$ signed tilts $t = \pm b/c$, times $5 \times 3$ momentum pairs and $3$ masses) together with the unit-square cross-products $4 \cdot 484 + 98 = 2034 < 2401 = 49^2$ ($j = 2$ at $g = 7$), $9 \cdot 9 + 2 = 83 > 49$ ($j = 4$ at $g = 7$), $9 > 4$ ($1/\pi < 1/2$ at $g = 2$), and $560/792 > 1/2$ ($z_0 = 2^{-21}$ lower witness). All five paired sabotage mutants (wrong shift sign, halved spin factor $1/(2\pi)$, overly weak $\pi$ bounds $\pi < 4$ and $\pi > 2$, and wrong determinant sign) fail with nonzero exit code while the unsabotaged control passes cleanly.

# Concluding remarks {#sec.concluding}

We have established the joint Type-I to Type-II Lifshitz scaling limit $t \to 1^-$ ($s = \sqrt{1 - t^2} \to 0^+$) along the critical curve $v = g s^2$ for two-dimensional massive tilted Dirac fermions with bounded rapidly decaying potentials $U \ge 0$ satisfying $\int_{\mathbb{R}} U(x, y)\,dy > 0$ on a nondegenerate interval. Conjugating the Birman-Schwinger operator by the escaping momentum boost $M_\beta$ isolates a rank-one spin channel $P_-$ (or $P_+$ for $t \to -1^+$) and compresses the transverse coordinate onto a normalized profile, proving operator-norm convergence at rate $O(s \log(2/s))$ to the one-dimensional nonlocal counting operator $T_z = D \sqrt{W}(p_x^2 + 2 D z)^{-1/2}\sqrt{W}$. Resolvent monotonicity and a lower-gap norm bound turn this operator convergence into an exact eigenvalue count in $[0, D s - s^3 z)$ whenever $1/g \notin \sigma(T_z)$, while Dirichlet-Neumann bracketing and uniform logarithmic rank-one subtraction certify the exact single-state regime in the full gap $(-s, s)$ for the unit square at $g = 2$.

Two scope boundaries apply to these results. First, the operator convergence and counting laws require the subcritical Type-I condition $|t| < 1$ ($s > 0$) and bounded rapidly decaying $U$ ($\alpha > 2$); the critical and supercritical Type-II regimes $|t| \ge 1$, where the spectral gap closes and the unperturbed operator has no isolated threshold, lie outside the present framework. Second, Theorem 1.2 requires $1/g$ to stay outside the discrete spectrum $\sigma(T_z)$, because an $O(s \log(2/s))$ perturbation at an exact threshold can shift a near-threshold eigenvalue across $D s - s^3 z$ in either direction.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/tilted-dirac-2d-lifshitz-limit-counting-operator (DOI: 10.5281/zenodo.25840103).

For independent verification, the pure-Python symbolic, multiprecision, and shifted-basis numerical suite (`code/verify.py`, wrapped by `code/run_all.py`) uses only `numpy`, `sympy`, and `mpmath` and runs single-threaded under `OMP_NUM_THREADS=1` via `python3 code/run_all.py`. The zero-libm C99 certifier (`code/certify_tilted_dirac.c`) is compiled and verified via `bash code/run_c99_cert.sh` with `-std=c99 -Wall -Wextra -Werror`, `-ffp-contract=off`, `-mno-fma`, and `-fno-builtin`, confirming `FMA=0`, zero `libm` symbols, byte-identical `-O0 == -O2 == UBSan` output across GCC 13.3.0 and GCC 15.2.0, and rejection of all five paired sabotage mutants (`results/c99_cert.txt`). The Lean 4 formalization (`lean/TiltedDirac.lean`, `lean/Challenge.lean`, `lean/AxiomsCheck.lean`) builds and passes `lake env leanchecker TiltedDirac` under Lean 4.36.0 (`results/lean_verify.txt`).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Barry Simon, whose weak-coupling planar bound-state analysis in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], together with L. Zelenko's periodic gap-edge bound-state estimates [Zel15] and M. B. Erdoğan and W. R. Green's planar Dirac threshold classification [EG16], established the fixed-dispersion spectral framework on which this Lifshitz-limit work builds.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

**[EG16]** M. B. Erdoğan and W. R. Green, *The Dirac equation in two dimensions: Dispersive estimates and classification of threshold obstructions*, arXiv:1606.00871 (2016).

**[Goer08]** M. O. Goerbig, J.-N. Fuchs, G. Montambaux, and F. Piéchon, *Tilted anisotropic Dirac cones in quinoid-type graphene and $\alpha$-(BEDT-TTF)$_2$I$_3$*, Phys. Rev. B **78** (2008), 045415, doi:10.1103/PhysRevB.78.045415.

**[Kob07]** A. Kobayashi, S. Katayama, Y. Suzumura, and H. Fukuyama, *Massless fermions in organic conductor*, J. Phys. Soc. Jpn. **76** (2007), 034711, doi:10.1143/JPSJ.76.034711.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Phys. **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.

**[Sim05]** B. Simon, *Trace Ideals and Their Applications*, 2nd ed., Mathematical Surveys and Monographs, vol. 120, American Mathematical Society, Providence, RI, 2005.

**[Zel15]** L. Zelenko, *Virtual bound levels in a gap of the essential spectrum of the Schroedinger operator with a weakly perturbed periodic potential*, arXiv:1505.07381 (2015).
