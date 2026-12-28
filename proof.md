# Experimental Critical Scaling of 3D Microwave Anderson Localization in Disordered Metal Aggregates (Partial Result)

**Problem:** [PC-2059 (`PC-002059`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2059) — *"Can the data identify a critical filling fraction and a size-scaling law for the divergence of the localization length as that fraction is approached?"*

**Scope & Claim Type:** Strictly **partial result**. This work does **not** perform a new microwave experiment on disordered aluminum aggregates at intermediate filling fractions, and **PC-2059 remains experimentally open**. Instead, it establishes: (i) a rigorous non-identifiability rank proof for `arXiv:2606.04897v1` plus local Fisher / Cramér–Rao lower bounds for a specified log-normal likelihood; (ii) exact analytic and 80-dps `mpmath.iv` certificates separating self-consistent theory (SCT), 3D orthogonal criticality, absorption masking, transmission cumulants, and level-spacing ratios; (iii) an exact vector-PDF reanalysis of `arXiv:2606.04897v1` Fig. 4A/4B framing horn-tip placement as a detection-plane sensitivity test with weighted residuals (without unsupported $\chi^2$ $p$-values), plus a conditional comparison limited to comparable overlapping-PEC-sphere ensembles within `arXiv:2408.04853v1` Table I's fitted range; and (iv) an independent zero-dependency C++17 OpenMP 3D Anderson transfer-matrix, Landauer recursive Green's function, and exact-diagonalization benchmark validating Slevin–Ohtsuki irrelevant-correction scaling (`arXiv:1307.4483v4`, `arXiv:1805.11781`) and absorption-induced breakdown of single-parameter scaling.

**Disjointness from `PC-1232` (`#11087`):** This submission shares zero theorems, derivations, simulations, dataset reanalyses, or primary-source errata with our prior optical dielectric submission `PC-1232` (`#11087`), which addressed dynamic SCT Laplace-shift invariance, Maxwell telegrapher distortion, broadband covariance pseudo-arrest, fluorescence floor tolerance, the elementary rational flux width $4(\Delta z)^2\xi/(2\Delta z+\xi)$, the `E_1` Jensen bound, the Cobus derivation of SM Eq. (S4), 3D ADE-Yee FDTD dielectric benchmarks, Zenodo `20937859`, the `arXiv:2203.02842v2` SI Sec. 5.1 CGS switch, and `arXiv:2408.04853v1` Table I `+` / Eq. (3) extra $r$ / Bevington factor $2$.

---

## 1. Direct Answer to PC-2059: Structural Non-Identifiability in `arXiv:2606.04897v1`

No — the published data in Goïcoechea et al. (`arXiv:2606.04897v1`, June 2026) **cannot** identify a critical filling fraction $\phi_c$ or a critical power-law exponent $\nu$ for $\xi(\phi) = \xi_0 (\phi - \phi_c)^{-\nu}$:

1. **Only two filling fractions with incommensurate morphologies.** The diffusive sample ($\phi = 15\%$, $D \simeq 0.85\,\mathrm{cm}^2/\mathrm{ns}$) consists of machined aluminum **flakes** ($3 \times 1 \times 0.1\,\mathrm{mm}^3$) mixed with polystyrene spheres ($r = 1\,\mathrm{mm}$, $n \sim 1.6$), whereas the localized sample ($\phi = 60\%$) consists of irregular aluminum **particles** (typical radius $\sim 2\,\mathrm{mm}$) with no polystyrene host. They do not lie on a single continuous $\phi$-family.
2. **Placeholder data archive.** Reference (41) of `arXiv:2606.04897v1` (PDF p. 14) prints `Repository name (2026), doi:10.1000.dataset-DOI`; no public Zenodo or HAL archive was found as of 2026-12-27.
3. **Rank deficiency (exact proof).** Even with five slab thicknesses $L \in \{6, 7, 8, 9, 10\}\,\mathrm{cm}$ at $\phi = 60\%$, the log-linearized model $\mu(\phi) \equiv \ln\xi(\phi) = a_0 - \nu\ln(\phi - \phi_c)$ with $a_0 = \ln\xi_0$ has Jacobian row
   $$J(\phi) = \left(1,\; \frac{\nu}{\phi - \phi_c},\; -\ln(\phi - \phi_c)\right).$$
   For $\nu \neq 0$, write $x = \phi - \phi_c > 0$. Any linear combination $g(x) = c_0 + c_1/x - c_2\ln x$ with $(c_0, c_1, c_2) \neq (0, 0, 0)$ has derivative $g'(x) = -(c_1 + c_2 x)/x^2$, which vanishes at most once on $(0, \infty)$ (at $x = -c_1/c_2$ when $c_2 \neq 0$ and $-c_1/c_2 > 0$, and never when $c_2 = 0, c_1 \neq 0$). By Rolle's theorem, $g(x)$ has at most two distinct positive roots. Consequently, for any $K_{\mathrm{uniq}}$ distinct filling fractions $\phi_i > \phi_c$ on a single morphology branch and any positive-definite noise covariance $\Sigma$, the Fisher information matrix $\mathcal{I} = J^T \Sigma^{-1} J$ satisfies
   $$\operatorname{rank}(\mathcal{I}) = \operatorname{rank}(J) = \min(K_{\mathrm{uniq}}, 3).$$
   Thus algebraic identifiability requires $K_{\mathrm{uniq}} \ge 3$ distinct filling fractions above $\phi_c$ on a single continuous morphology family. At $K_{\mathrm{uniq}} = 1$ ($\phi = 60\%$), $\operatorname{rank}(\mathcal{I}) = 1$, leaving a two-dimensional exact nullspace in $(a_0, \phi_c, \nu)$. The authors explicitly state in their Conclusion that fine-tuning $\phi$ and $L$ for finite-size scaling and measuring $\nu$ remain future work.

---

## 2. Certified Analytical Theorems & Optimal Experimental Design

All symbolic identities are verified in `SymPy 1.14.0` and numerical constants certified at 80-digit precision (`mpmath.iv.dps = 80`) in `data/analytic_certificates.json`.

### 2.1 Theorem 1a: Mean-Field Exponent of SCT SM Eq. (S4) vs. 3D Orthogonal Criticality

In `arXiv:2606.04897v1` SM Eq. (S4) (PDF p. S3), the self-consistent theory (SCT) localization length below the Ioffe–Regel mobility edge $k\ell = 1$ is
$$\frac{\xi}{\ell} = \frac{6(k\ell)^2}{1 - (k\ell)^4}.$$
Setting $\varepsilon = 1 - k\ell \to 0^+$, SymPy yields the exact Laurent expansion
$$\frac{\xi}{\ell} = \frac{3}{2\varepsilon} - \frac{3}{4} - \frac{9}{8}\varepsilon - \frac{9}{16}\varepsilon^2 + O(\varepsilon^3).$$
At $\varepsilon = 10^{-12}$, the 80-dps `mpmath.iv` difference between the exact rational expression and this truncation is $9.375\times 10^{-38}$ (`data/analytic_certificates.json`). Thus, for any smooth relation $1 - k\ell \propto (\phi - \phi_c)$, SCT predicts **$\nu_{\mathrm{SCT}} = 1$** identically (matching the one-loop $(2+\epsilon)$-expansion $\nu = 1/\epsilon = 1$ noted in Evers & Mirlin, `arXiv:0707.4378v1`, Sec. II.B.3), in stark contrast to the 3D orthogonal exponent **$\nu_{3\mathrm{DO}} = 1.572 \pm 0.003$** (Slevin & Ohtsuki, `arXiv:1805.11781`, Eq. (34)).

### 2.2 Theorem 1b: Local Fisher Bounds for a Specified Log-Normal Likelihood

To illustrate local parameter conditioning (without claiming a minimum experimental sample count or hypothesis-test significance), consider the independent log-normal likelihood
$$\ln\hat\xi_i \stackrel{\mathrm{indep.}}{\sim} \mathcal{N}\!\left(a_0 - \nu\ln(\phi_i - \phi_c),\; \sigma_{\ln\xi}^2\right), \qquad i = 1, \dots, K,$$
with known constant $\sigma_{\ln\xi} > 0$ ($\sigma_{\ln\xi} \approx \sigma_\xi/\xi$ at leading order for small relative error). Under this exact likelihood, the Fisher information matrix is $\mathcal{I}(\theta) = \sigma_{\ln\xi}^{-2} J(\theta)^T J(\theta)$ with no small-noise approximation. Evaluated locally at fiducial $(\phi_c, \nu) = (0.45, 1.572)$, the asymptotic Cramér–Rao lower bounds (CRLBs) $\sigma_{\theta_m,\mathrm{CRLB}} = \sigma_{\ln\xi}\sqrt{(\mathcal{I}_1^{-1})_{mm}}$ (where $\mathcal{I}_1 = J^T J$) and parameter correlation $\rho(\hat\phi_c, \hat\nu) = (\mathcal{I}_1^{-1})_{23} / \sqrt{(\mathcal{I}_1^{-1})_{22}(\mathcal{I}_1^{-1})_{33}}$ for representative fixed-morphology grids are:

| Design | $K$ | $\phi_i$ | $\operatorname{rank}(\mathcal{I}_1)$ | $\sigma_{a_0}/\sigma_{\ln\xi}$ | $\sigma_{\phi_c}/\sigma_{\ln\xi}$ | $\sigma_{\nu}/\sigma_{\ln\xi}$ | $\rho(\hat\phi_c, \hat\nu)$ | $\sigma_{\nu,\mathrm{CRLB}}$ ($\sigma_{\ln\xi}=0.05$) | $\sigma_{\nu,\mathrm{CRLB}}$ ($\sigma_{\ln\xi}=0.10$) |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2606_single_loc_K1` | 1 | $\{0.60\}$ | 1 | $\infty$ | $\infty$ | $\infty$ | — | $\infty$ | $\infty$ |
| `minimal_K3` | 3 | $\{0.50, 0.55, 0.62\}$ | 3 | 9.9383 | 0.38996 | 7.2523 | $-0.9873$ | 0.3626 | 0.7252 |
| `K4_tight` | 4 | $\{0.49, 0.52, 0.56, 0.62\}$ | 3 | 6.7924 | 0.21327 | 4.5284 | $-0.9786$ | 0.2264 | 0.4528 |
| `K5_balanced` | 5 | $\{0.48, 0.50, 0.53, 0.57, 0.62\}$ | 3 | 4.9856 | 0.12038 | 3.0396 | $-0.9711$ | 0.1520 | 0.3040 |
| `K6_wide` | 6 | $\{0.47, 0.49, 0.52, 0.55, 0.59, 0.64\}$ | 3 | 3.1838 | 0.05614 | 1.7887 | $-0.9540$ | 0.0894 | 0.1789 |
| `K8_dense` | 8 | $\{0.47, 0.485, 0.50, 0.52, 0.545, 0.575, 0.61, 0.65\}$ | 3 | 2.6474 | 0.04953 | 1.5009 | $-0.9476$ | 0.0750 | 0.1501 |

These values exhibit strong local collinearity ($\rho(\hat\phi_c, \hat\nu) \in [-0.987, -0.948]$) and serve strictly as local asymptotic lower bounds for unbiased estimation under the idealized log-normal likelihood above. While algebraic identifiability requires $K_{\mathrm{uniq}} \ge 3$ distinct $\phi_i > \phi_c$ on a single morphology branch, **no minimum sample count for hypothesis testing and no significance claims** (e.g., vs. $\nu_{\mathrm{SCT}} = 1$, $\nu_U = 1.43$, or $\nu_{\mathrm{Sp}} = 1.375$) are made here, because those require a dedicated power calculation accounting for finite sample sizes $L$, irrelevant scaling corrections, nuisance parameters ($w_0, z_{\mathrm{shift}}$), possible $\phi$-dependent absorption, and realistic correlated measurement uncertainties. (For reference, `arXiv:2606.04897v1` quotes $\xi = 0.55 \pm 0.1\,\mathrm{cm}$, i.e., $\pm 18\%$ spread, at its single localized $\phi = 60\%$ sample.)

### 2.3 Theorem 1c: Exact Absorption-Masking Effective-Exponent Law

If an amplitude-decay measurement yields an apparent inverse decay length $\xi_{\mathrm{meas}}^{-1}(\phi) = \xi(\phi)^{-1} + L_a^{-1}$ with $\xi(\phi) = \xi_0 (\phi - \phi_c)^{-\nu}$ and uniform absorption length $L_a > 0$, then the exact local logarithmic derivative is
$$\nu_{\mathrm{eff}}(\phi; L_a) \equiv (\phi - \phi_c)\frac{d\ln\xi_{\mathrm{meas}}^{-1}}{d(\phi - \phi_c)} = \frac{\nu}{1 + \xi(\phi)/L_a} < \nu.$$
SymPy residual is identically zero. As $\phi \to \phi_c^+$, $\xi/L_a \to \infty$ and $\nu_{\mathrm{eff}}$ decreases continuously from $\nu$ toward $0$. At $\nu = 1.572$, $\nu_{\mathrm{eff}} = 1.000$ holds **only at the single point $\xi / L_a = 0.572$** (i.e., $L_a \approx 1.75\,\xi$, which is substantial rather than mild absorption), and does not yield a constant mean-field plateau. (Transverse-spreading ratios cancel uniform exponential absorption, which avoids this specific bias provided the measurement remains above the noise floor and free of surface waves and broadband filtering distortion.)

### 2.4 Theorem 1d: Exact Higher Cumulants of `arXiv:2408.04853v1` Eqs. (4)–(5)

From the diagrammatic generating function (`arXiv:2408.04853v1` Eqs. (4)–(5), PDF p. 4),
$$\Phi_{\mathrm{con}}(x) = \langle g\rangle \ln^2\!\left(\sqrt{1 + x/\langle g\rangle} + \sqrt{x/\langle g\rangle}\right) = \langle g\rangle\,\operatorname{arsinh}^2\!\left(\sqrt{x/\langle g\rangle}\right),$$
exact series inversion of $K(-u) = -\Phi_{\mathrm{con}}(u)$ gives the first four cumulants of $s_a = T_a / \langle T_a \rangle$:
$$\kappa_1 = 1, \qquad \kappa_2 = \operatorname{Var}(s_a) = \frac{2}{3\langle g\rangle}, \qquad \kappa_3 = \frac{16}{15\langle g\rangle^2}, \qquad \kappa_4 = \frac{96}{35\langle g\rangle^3},$$
with normalized second moment $I_2 = \langle s_a^2 \rangle = 1 + 2/(3\langle g\rangle)$. At $z = 0.7$, the $\operatorname{arsinh}$/logarithm identity agrees to $1.054\times 10^{-81}$ in 80-dps `mpmath`.

### 2.5 Theorem 1e: Exact Level-Spacing Ratios (Atas et al., `arXiv:1212.5611`)

For consecutive spacings $s_n = e_{n+1} - e_n$ and $\tilde{r}_n = \min(s_n/s_{n-1}, s_{n-1}/s_n) \in [0, 1]$, we verify symbolically and via 80-dps quadrature:
- **Poisson:** $P(r) = (1+r)^{-2}$, normalization $1$, inversion symmetry $P(r) - r^{-2}P(1/r) = 0$, and $\langle\tilde{r}\rangle_{\mathrm{Poisson}} = 2\ln 2 - 1 \approx 0.386294$.
- **Wigner-like surmises ($\beta = 1, 2, 4$):** $P_W(r) = Z_\beta^{-1} (r + r^2)^\beta / (1 + r + r^2)^{1 + 3\beta/2}$, exact inversion symmetry, normalization error $< 10^{-50}$, and:
  - GOE ($\beta = 1$, $Z_1 = 8/27$): $\langle\tilde{r}\rangle_W = 4 - 2\sqrt{3} \approx 0.535898$ (large-$N$ fit reported in Table I: $0.5307(1)$).
  - GUE ($\beta = 2$, $Z_2 = 4\pi/(81\sqrt{3})$): $\langle\tilde{r}\rangle_W = 2\sqrt{3}/\pi - 1/2 \approx 0.602658$.
  - GSE ($\beta = 4$, $Z_4 = 4\pi/(729\sqrt{3})$): $\langle\tilde{r}\rangle_W = 32\sqrt{3}/(15\pi) - 1/2 \approx 0.676168$.

### 2.6 Theorem 1f: SI Drude-Metal Skin Depth & Loss Budget at $f_0 = 22.25\,\mathrm{GHz}$

Using exact SI constants ($\lambda_0 = 1.3474\,\mathrm{cm}$, $Z_0 = 376.73\,\Omega$, typical particle radius $r = 2\,\mathrm{mm}$), $\delta_s = \sqrt{2/(\omega_0 \mu_0 \sigma_0)}$ and $R_s = (\sigma_0 \delta_s)^{-1}$:

| Material | $\sigma_0$ ($\mathrm{S/m}$) | $\delta_s$ ($\mu\mathrm{m}$) | $\delta_s / r$ ($r=2\,\mathrm{mm}$) | $R_s$ ($\Omega$) | $4R_s/Z_0$ | $\omega_0\varepsilon_0/\sigma_0$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Crystalline Al | $3.8\times 10^7$ | 0.54735 | $2.74\times 10^{-4}$ | 0.04808 | $5.10\times 10^{-4}$ | $3.26\times 10^{-8}$ |
| Crystalline Cu | $5.8\times 10^7$ | 0.44304 | $2.22\times 10^{-4}$ | 0.03892 | $4.13\times 10^{-4}$ | $2.13\times 10^{-8}$ |
| Crystalline Ag | $6.1\times 10^7$ | 0.43201 | $2.16\times 10^{-4}$ | 0.03795 | $4.03\times 10^{-4}$ | $2.03\times 10^{-8}$ |
| Defective Al (`2203`) | $3.8\times 10^4$ | 17.30866 | $8.65\times 10^{-3}$ | 1.52038 | $1.61\times 10^{-2}$ | $3.26\times 10^{-5}$ |

Note that `arXiv:2606.04897v1` SM p. S2 states a penetration depth of "$\sim 0.1\,\mu\mathrm{m}$"; crystalline Al at $22.25\,\mathrm{GHz}$ is actually $0.547\,\mu\mathrm{m}$ (still sub-micron and $< 3\times 10^{-4} r$, justifying the PEC approximation for clean spheres, whereas oxidized/defective Al increases $R_s$ by $\sqrt{1000} = 31.6\times$).

### 2.7 Theorem 1g: Exact Root of `arXiv:2203.02842v2` Scaling Function $\beta(g)$

For $\beta(g) = 2 - (1+g)\ln(1 + 1/g)$ (`arXiv:2203.02842v2`, p. 5), SymPy gives the exact large-$g$ expansion
$$\beta(g) = 1 - \frac{1}{2g} + \frac{1}{6g^2} - \frac{1}{12g^3} + O(g^{-4}),$$
and 80-dps `mpmath.findroot` places the unique critical fixed point $\beta(g_c) = 0$ at
$$g_c = 0.2550009749\ldots \quad (\text{residual } 0.0\text{ at 80 dps}).$$
For comparison, `arXiv:2408.04853v1` Table I reports $g_c = 0.40 \pm 0.01$ ($r = 25\,\mathrm{nm}$), $0.27 \pm 0.01$ ($50\,\mathrm{nm}$), $0.23 \pm 0.01$ ($75\,\mathrm{nm}$), and $0.24 \pm 0.01$ ($100\,\mathrm{nm}$): the full four-row mean is $0.2850$, while the $r \ge 50\,\mathrm{nm}$ three-row mean is $0.2467$, bracketing $0.255001$.

---

## 3. Exact Vector-PDF Reanalysis of `arXiv:2606.04897v1` Fig. 4A & 4B

Unlike pixel digitization, the vector content stream of `figure_4.pdf` encodes tick coordinates, error bars, and circular marker vertices directly in floating-point PDF points. Linear axis calibration yields maximum residuals of $3.6\times 10^{-15}\,\mathrm{cm}$ ($x$) and $1.9\times 10^{-4}\,\mathrm{cm}^2$ ($y$) for Panel A, and $1.9\times 10^{-4}\,\mathrm{cm}$ ($x$) and $3.9\times 10^{-4}\,\mathrm{cm}^2$ ($y$) for Panel B (`data/experimental_datasets.json`).

**Surface vs. interior observables and why aperture and depth shift the same intercept.** In `arXiv:2606.04897v1` SM Eqs. (S5)–(S12), the two plotted formulas correspond to different physical observables:
- **Surface (transmitted flux, Panel A, Eq. (2) / SM Eq. (S11)):** evaluates the normal diffusive flux $T(\mathbf{q}_\perp,\Omega) = -D(z,\Omega)\partial_z C(\mathbf{q}_\perp, z, z', \Omega)|_{z=L}$ at the exit boundary subject to the Milne/Robin boundary condition SM Eq. (S5), then convolves with a Gaussian $e^{-q_\perp^2 w_0^2/4}$. Expanding Eq. (2) for $L - z_{\mathrm{shift}} \gg \xi$ gives
  $$w_{\infty,\mathrm{surf}}^2(L) \simeq w_0^2 + 2(L - z_{\mathrm{shift}})\xi\!\left[1 - \frac{\xi}{4(L - z_{\mathrm{shift}})}\right] = 2\xi\,L + \underbrace{\left(w_0^2 - 2\xi z_{\mathrm{shift}} - \tfrac{1}{2}\xi^2\right)}_{c_{\mathrm{surf}}}.$$
- **Interior (energy density, Panel B, SM Eq. (S12)):** evaluates the internal Green's function $C(\mathbf{q}_\perp, z, z', \Omega)$ at an interior plane $z = L - 1.5\,\mathrm{cm}$ *without* the boundary flux derivative $-\!D\partial_z$, leaving the exit boundary $1.5\,\mathrm{cm}$ downstream (valid for $z',\, z-z',\, L-z \gg \xi$, Fig. S3B caption). Expanding SM Eq. (S12) gives
  $$w_{\infty,\mathrm{int}}^2(L) \simeq w_0^2 + 2(L - z_{\mathrm{shift}})\xi\!\left[1 + \frac{\xi}{2(L - z_{\mathrm{shift}})}\right] = 2\xi\,L + \underbrace{\left(w_0^2 - 2\xi z_{\mathrm{shift}} + \xi^2\right)}_{c_{\mathrm{int}}}.$$

In both formulas, the $1/\Delta z$ factor cancels identically, so **both are strictly affine in $L$ with the exact same slope $2\xi$**, and their constant intercepts differ by $c_{\mathrm{int}} - c_{\mathrm{surf}} = +\frac{3}{2}\xi^2$. Consequently, the aperture width $w_0$, the effective plane offset $z_{\mathrm{shift}}$, and the surface-vs.-interior term ($-\frac{1}{2}\xi^2$ vs. $+\xi^2$) all enter **solely through the single scalar intercept $c$**. On $w_\infty^2(L)$ alone, varying $w_0$, varying $z_{\mathrm{shift}}$, and switching between Eq. (2) and SM Eq. (S12) are exact reparameterizations of the same two-parameter line $w_\infty^2(L) = c + 2\xi L$, shifting the inferred $z_{\mathrm{shift}}$ between Eq. (2) and Eq. (S12) by exactly $+\frac{3}{4}\hat\xi$.

**Weighted residuals rather than significance tests.** `arXiv:2606.04897v1` does not define the Fig. 4 error bars (e.g., whether half-bars $h_i$ represent $1\sigma$ standard deviations, SEMs, or temporal fluctuation scatter over $t > 7\,\mathrm{ns}$ in experiment / $t > 15\,\mathrm{ns}$ in simulation) and does not report inter-$L$ covariance (note SM p. S2 increments $L$ by adding particles to the same container, which can correlate errors across $L$). Accordingly, we do **not** report $\chi^2$ $p$-values or hypothesis-test rejections for Fig. 4A/4B; we report descriptive weighted residuals $r_i \equiv (w_{\infty,i}^2 - \hat{w}_{\infty,i}^2)/h_i$, weighted residual sums $S_w \equiv \sum_i r_i^2$, $S_w/\mathrm{dof}$, and unweighted RMS ($\mathrm{cm}^2$).

### 3.1 Panel A (Experiment, $\phi = 60\%$): Horn-Insertion-Depth Sensitivity Test

In the experiment, the receiving horn is physically inserted $1.5\,\mathrm{cm}$ into the sample, while SM p. S6 states that microwaves still propagate through disordered material inside the horn and therefore treats detection as sitting at $z = L$ ($\Delta z = L - 3.0\,\mathrm{cm}$) with Eq. (2). Replacing $z_{\mathrm{det}} = L$ by $z_{\mathrm{det}} = L - 1.5\,\mathrm{cm}$ ($\Delta z = L - 4.5\,\mathrm{cm}$) is therefore treated strictly as a **detection-plane sensitivity test**, not a claimed error in the paper.

Extracted points ($h_i$ = plotted half-bar length):

| $L$ (cm) | $w_\infty^2$ ($\mathrm{cm}^2$) | $h_i$ ($\mathrm{cm}^2$) | $\xi_{\mathrm{eff}}(L)$ from Eq. (2), $\Delta z = L - 3.0\,\mathrm{cm}$ (propagated $\pm h_i$ sensitivity) |
| :---: | :---: | :---: | :---: |
| 6.0 | 4.5437 | 0.3632 | $0.4165 \pm 0.0651$ |
| 7.0 | 6.2908 | 0.5708 | $0.5380 \pm 0.0765$ |
| 8.0 | 7.2278 | 0.5164 | $0.5233 \pm 0.0545$ |
| 9.0 | 9.5153 | 0.7243 | $0.6320 \pm 0.0637$ |
| 10.0 | 10.7769 | 0.7023 | $0.6318 \pm 0.0525$ |

The upward drift of point-by-point $\xi_{\mathrm{eff}}(L)$ by $+51.7\%$ from $L = 6$ to $10\,\mathrm{cm}$ mirrors Fig. 3A's caption ($\xi = 0.4, 0.5, 0.6\,\mathrm{cm}$ for $L = 6, 8, 10\,\mathrm{cm}$). Model comparison (descriptive weighted residuals only; no $p$-values):

| Model (Panel A) | $\hat{\xi}$ (cm) | Extra param | $S_w$ | $S_w/\mathrm{dof}$ | RMS ($\mathrm{cm}^2$) | Weighted residuals $r_i$ ($L = 6,7,8,9,10$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| Eq. (2), $z_{\mathrm{det}} = L$ ($\Delta z = L - 3.0$), $w_0 = 1.46$ (paper) | 0.5566 | — | 8.4224 | 2.106 | 0.7027 | $[-2.127,\,-0.243,\,-0.610,\,+1.186,\,+1.435]$ |
| Eq. (2), horn-tip sensitivity $z_{\mathrm{det}} = L - 1.5$, $w_0 = 1.46$ | 0.8326 | none | 1.5971 | 0.399 | 0.2892 | $[+0.718,\,+0.600,\,-0.746,\,+0.327,\,-0.238]$ |
| SM Eq. (S12), horn-tip sensitivity $z_{\mathrm{det}} = L - 1.5$, $w_0 = 1.46$ | 0.7107 | none | 1.6216 | 0.405 | 0.3300 | $[-0.620,\,+0.176,\,-0.743,\,+0.666,\,+0.459]$ |
| Eq. (2), $\Delta z = L - 3.0$, free $w_0$ | 0.7744 | $\hat{w}_0 = 0.429\,\mathrm{cm}$ | 0.9630 | 0.321 | 0.2539 | $[+0.037,\,+0.371,\,-0.775,\,+0.467,\,+0.073]$ |
| Eq. (2), $w_0 = 1.46$, free $z_{\mathrm{shift}}$ | 0.7744 | $\hat{z}_{\mathrm{shift}} = 4.258\,\mathrm{cm}$ | 0.9630 | 0.321 | 0.2539 | $[+0.037,\,+0.371,\,-0.775,\,+0.467,\,+0.073]$ |
| SM Eq. (S12), $w_0 = 1.46$, free $z_{\mathrm{shift}}$ | 0.7744 | $\hat{z}_{\mathrm{shift}} = 4.838\,\mathrm{cm}$ | 0.9630 | 0.321 | 0.2539 | $[+0.037,\,+0.371,\,-0.775,\,+0.467,\,+0.073]$ |
| Eq. (2), $\Delta z = L - 3.0$, $\xi(L) = \xi_8 (L/8)^\eta$ | $\xi_8 = 0.5446$ | $\hat{\eta} = +0.7627$ | 1.0130 | 0.338 | 0.2747 | $[-0.319,\,+0.605,\,-0.390,\,+0.569,\,-0.263]$ |

The baseline residuals tilt monotonically from $-2.127$ ($L=6$) to $+1.435$ ($L=10$). In the horn-tip sensitivity test ($\Delta z: L - 3.0 \to L - 4.5$ at fixed $w_0 = 1.46\,\mathrm{cm}$), $S_w$ drops from `8.422` to `1.597` (Eq. (2)) or `1.622` (SM Eq. (S12)) and $\hat\xi$ increases by $+28\text{--}50\%$ ($0.557 \to 0.711\text{--}0.833\,\mathrm{cm}$). Illustrating the exact intercept degeneracy, the three free-intercept fits give the identical line ($c = -4.7627\,\mathrm{cm}^2$, $\hat\xi = 0.7744\,\mathrm{cm}$, $S_w = 0.9630$), with $\hat{z}_{\mathrm{shift,int}} - \hat{z}_{\mathrm{shift,surf}} = 4.8385 - 4.2577 = 0.5808\,\mathrm{cm} = \frac{3}{4}\hat\xi$ identically; likewise, the fixed horn-tip shift under Eq. (2) at $\hat\xi = 0.8326\,\mathrm{cm}$ lowers the intercept by $-3\hat\xi = -2.4979\,\mathrm{cm}^2$ (equivalent to $w_{0,\mathrm{eff}}^2 = 1.46^2 - 2.4979 = -0.3663\,\mathrm{cm}^2 < 0$, whereas under SM Eq. (S12) at $\hat\xi = 0.7107\,\mathrm{cm}$ it gives $w_{0,\mathrm{eff}} = 0.8701\,\mathrm{cm}$). Independently calibrating $w_0$ and the effective detection plane (or measuring thinner slabs) is required to break this degeneracy.

### 3.2 Panel B (FDTD PEC, $\phi = 60\%$): Opposite-Sign Residual Tilt

Extracted points: $L = 5, 6, 8, 10, 12\,\mathrm{cm}$ with $w_\infty^2 = 5.0207 \pm 0.3859$, $8.0343 \pm 0.8004$, $11.1833 \pm 0.8295$, $13.5862 \pm 0.7455$, $18.1225 \pm 1.5185\,\mathrm{cm}^2$ ($\pm h_i$ denotes plotted half-bar length, without asserting Gaussian $1\sigma$ calibration or independence across $L$).

Under SM Eq. (S12) with $z' = 3.0\,\mathrm{cm}$ and interior plane $z = L - 1.5\,\mathrm{cm}$ ($\Delta z = L - 4.5\,\mathrm{cm}$):

| Model (Panel B) | $\hat{\xi}$ (cm) | $S_w$ | $S_w/\mathrm{dof}$ | RMS ($\mathrm{cm}^2$) | Weighted residuals $r_i$ |
| :--- | :---: | :---: | :---: | :---: | :--- |
| All 5, $w_0 = \sqrt{0.25^2 + 1.46^2} = 1.4812\,\mathrm{cm}$ (Fig. S3B) | 1.0457 | 10.6210 | 2.655 | 1.0553 | $[+1.781,\,+2.011,\,+0.694,\,-1.615,\,-0.560]$ |
| All 5, intensity-FWHM $w_{0,I} = 2.4/(2\sqrt{\ln 2}) = 1.4413\,\mathrm{cm}$ (SM p. S6) | 1.0588 | 11.9386 | 2.985 | 1.1107 | $[+1.978,\,+2.073,\,+0.691,\,-1.689,\,-0.631]$ |
| All 5, field-FWHM convention check $\sqrt{2}\,w_{0,I} = 2.0384\,\mathrm{cm}$ | 0.8254 | 4.5937 | 1.148 | 0.6607 | $[-1.661,\,+0.902,\,+0.686,\,-0.443,\,+0.596]$ |
| All 5, affine / free $w_0 = 1.8865$ (equiv. free $z_{\mathrm{shift}} = 3.7353\,\mathrm{cm}$) | 0.8924 | 3.0832 | 1.028 | 0.6135 | $[-0.588,\,+1.252,\,+0.701,\,-0.784,\,+0.252]$ |
| All 5, power-law $\xi(L) = \xi_8(L/8)^\eta$ ($\hat{\eta} = -0.3775$) | $\xi_8 = 1.0854$ | 2.2034 | 0.735 | 0.6556 | $[-0.387,\,+0.933,\,+0.257,\,-0.775,\,+0.718]$ |
| Drop $L = 5\,\mathrm{cm}$ ($z - z' = 0.5\,\mathrm{cm} < \xi$) | 1.0215 | 7.1040 | 2.368 | 1.0739 | $[+2.164,\,+0.958,\,-1.191,\,-0.288]$ |
| Drop $L = 5, 6\,\mathrm{cm}$ ($L \ge 8\,\mathrm{cm}$) | 0.9967 | 2.0831 | 1.042 | 0.6727 | $[+1.228,\,-0.758,\,-0.010]$ |

Panel B exhibits the **opposite-sign** residual tilt to Panel A (positive at $L = 5, 6\,\mathrm{cm}$, negative at $L = 10, 12\,\mathrm{cm}$; $\hat\eta = -0.3775$ vs. Panel A's $+0.7627$), which diminishes once the thinnest slabs ($L = 5, 6\,\mathrm{cm}$, where $z - z' = 0.5\text{--}1.5\,\mathrm{cm}$ violates $z - z' \gg \xi$ required by SM Eq. (S12), Fig. S3B caption) are excluded. Again, no significance claim is attached to $\Delta S_w$ without published bar definitions and inter-$L$ covariance.

---

## 4. Conditional Packing Audit for Comparable Overlapping PEC Spheres

By exact PEC Maxwell scale invariance in vacuum, the mobility edge of uncorrelated overlapping PEC spheres depends solely on $(f, k_c r)$. We restrict this quantitative comparison **strictly to comparable overlapping-PEC-sphere ensembles** and **strictly within `arXiv:2408.04853v1` Table I's fitted range $f \in [0.48, 0.67]$**, with **no extrapolation** outside $[0.48, 0.67]$.

**Reference mobility-edge table (`arXiv:2408.04853v1` Table I, PDF p. 2; $L\times L\times L$ cubes, $L/\lambda_0 \in \{3, 5, 7\}$):**

| $r$ (nm) | $f$ | Tabulated mobility edge $k_c r = (\omega_c/c)r$ | $\lambda_c = 2\pi r / (k_c r)$ (nm) | $g_c$ |
| :---: | :---: | :---: | :---: | :---: |
| 25 | 0.48 | $0.22 \pm 0.01$ | 714.0 | $0.40 \pm 0.01$ |
| 50 | 0.55 | $0.44 \pm 0.02$ | 714.0 | $0.27 \pm 0.01$ |
| 75 | 0.61 | $0.66 \pm 0.03$ | 714.0 | $0.23 \pm 0.01$ |
| 100 | 0.67 | $0.93 \pm 0.05$ | 675.6 | $0.24 \pm 0.01$ |

**Explicit WLS fit and assumptions:** Fitting $k_c r = a + b f$ across $f \in [0.48, 0.67]$ gives
$$a = -1.4437 \pm 0.0872, \qquad b = 3.4593 \pm 0.1707, \qquad S_w = 2.2987\ (\text{dof} = 2,\ r_i = [+0.322,\,-0.947,\,-0.216,\,+1.119]),$$
yielding $p = 0.3168$ *only under* the explicit assumptions that: (i) $k_c r(f)$ is linear on $[0.48, 0.67]$ (consecutive slopes steepen slightly: $3.143, 3.667, 4.500$; a quadratic sensitivity check gives $S_w = 0.0334$, $\text{dof} = 1$, shifting in-range predictions by $\le 0.034$); (ii) the four printed Table I uncertainties ($0.01, 0.02, 0.03, 0.05$) act as independent $1\sigma$ Gaussian standard errors with no published covariance; (iii) PEC scale invariance holds between `2408`'s cubes and `2203`/`2606`'s wide slabs; and (iv) **no extrapolation** is made outside $f \in [0.48, 0.67]$.

**Pulse centers vs. mobility edges:** Importantly, neither `arXiv:2203.02842v2` Fig. 4d nor `arXiv:2606.04897v1` FDTD reports a measured mobility edge $k_c r$; both report **excitation pulse center parameters $kr_0$** (for `2203`, $\lambda_0 = 650\,\mathrm{nm}$ with $90\,\mathrm{nm}$ bandwidth, i.e., $605\text{--}695\,\mathrm{nm}$ for $\pm 45\,\mathrm{nm}$, giving $kr_0 = 0.4833$ and band $kr \in [0.4520, 0.5193]$; for `2606` FDTD, $f_0 = 22\,\mathrm{GHz}$, $\lambda_0 = 1.3627\,\mathrm{cm}$, giving $kr_0 = 0.8530$, or $0.8547$ using printed $\lambda_0 = 1.36\,\mathrm{cm}$; FDTD pulse bandwidth is not stated).

| Overlapping-PEC-sphere comparison | Pulse center $kr_0$ (type) | `2408` mobility-edge reference $k_c r$ (row / in-range fit) | $kr_0 / k_c r$ | In-range Boolean-overlap check ($f_{\mathrm{true}} = 1 - e^{-f_0}$) |
| :--- | :---: | :---: | :---: | :--- |
| `2203` Fig. 3/4d ($r=50\,\mathrm{nm}$, $f=0.48$, slab) vs. **`2408` $r=50\,\mathrm{nm}$, $f=0.55$ row** | 0.4833 (band $[0.4520, 0.5193]$; pulse center) | $0.44 \pm 0.02$ (printed row, $\lambda_c \approx 714\,\mathrm{nm}$; different $f$) | 1.0985 (band $[1.0273, 1.1802]$) | Different $f$ ($0.48$ vs. $0.55$); `2203` Fig. 3c/d also plots $f=0.55$ without quoting $\omega_c$. |
| `2203` Fig. 4d ($r=50\,\mathrm{nm}$, $f=0.48$, slab) vs. **`2408` $r=25\,\mathrm{nm}$, $f=0.48$ row** | 0.4833 (band $[0.4520, 0.5193]$; pulse center) | $0.22 \pm 0.01$ (printed $r=25\,\mathrm{nm}$ row; WLS: $0.2168 \pm 0.0097$) | 2.1969 (vs. row); 2.2295 (vs. WLS) | $f_{\mathrm{true}}=0.48 \Rightarrow f_0 = 0.6539 \in [0.48, 0.67]$: WLS $k_c r = 0.8185 \pm 0.0263$ (quad: $0.8524 \pm 0.0346$), above entire band. |
| `2606` FDTD PEC ($r=0.185\,\mathrm{cm}$, $f=0.60$, slab) vs. `2408` WLS at $f=0.60$ | 0.8530 (pulse center, $22\,\mathrm{GHz}$) | WLS: $0.6319 \pm 0.0178$ (quad: $0.6240 \pm 0.0186$) | 1.3499 (lin); 1.3669 (quad) | $f_0 = 0.9163 \notin [0.48, 0.67]$ (**not extrapolated**); see forward check below. |

**In-range forward Boolean-overlap check (no extrapolation):** Mapping `2408`'s four tabulated rows $f_0 \in \{0.48, 0.55, 0.61, 0.67\}$ under the infinite uncorrelated monodisperse Boolean relation $f_{\mathrm{true}} = 1 - e^{-f_0}$ yields $f_{\mathrm{true}} \in \{0.3812, 0.4231, 0.4566, 0.4883\}$. Thus `2408`'s highest tabulated row ($f_0 = 0.67 \mapsto f_{\mathrm{true}} = 0.4883$, still below $0.60$ and right near $0.48$) already has tabulated $k_c r = 0.93 \pm 0.05 > 0.8530$, without fitting or extrapolating past $f = 0.67$. (For completeness, inverting the linear fit at `2606` FDTD's $kr_0 = 0.8530$ gives $f_c = 0.6639 \in [0.48, 0.67]$, and at `2203`'s $kr_0 = 0.4833$ gives $f_c = 0.5571 \in [0.48, 0.67]$.)

**Excluded non-comparable cases (not included in the PEC-sphere ratio table):**
- **`2606` Exp Al ($\phi = 0.60$, $r \sim 2\,\mathrm{mm}$, $f_0 = 22.25\,\mathrm{GHz}$ pulse center with $1.5\,\mathrm{GHz}$ width):** weighed physical volume fraction of *irregular, non-overlapping* aluminum particles with finite conductivity; not an overlapping-PEC-sphere ensemble.
- **`2203` Fig. 4e Al ($f = 0.60$, $r = 0.28\,\mathrm{cm}$, $\sim 20\,\mathrm{GHz}$):** defective finite-conductivity aluminum ($\sigma_0 = 3.8\times 10^4\,\mathrm{S/m}$, $\delta_s = 18.256\,\mu\mathrm{m}$ at $20\,\mathrm{GHz}$, $\delta_s/r = 0.00652$, $\alpha \approx 0.2\,\mathrm{cm}^{-1}$) in a slab; not lossless PEC.

**Caveat (conditional finding):** Because the private Tidy3D sphere-packing generation scripts were not inspected, we do **not** claim an error in any paper; the conditional discrepancy among overlapping-PEC-sphere runs may reflect nominal vs. true excluded volume fraction, cube-vs.-slab geometry/boundary conditions, grid discretization ($\lambda_0/20$), or comparing pulse centers $kr_0$ against measured mobility edges $k_c r$. Future microwave scaling experiments must report mass/density-measured $\phi_{\mathrm{true}}$ alongside morphology.

---

## 5. Independent C++17 OpenMP 3D Anderson Model Benchmarks

We implement `anderson3d_fss.cpp` (zero external dependencies, compiled with `g++ 14.3.0 -O3 -std=c++17 -Wall -Wextra -Werror -fopenmp`, deterministic `SplitMix64` seeding) on NERSC Perlmutter CPU compute nodes (Slurm jobs `64037257` and `64037592`).

### 5.1 Transfer-Matrix Method & Slevin–Ohtsuki Irrelevant-Correction FSS

Simple cubic lattice at band center $E = 0$, box disorder $W_i \in [-W/2, W/2]$, periodic transverse BCs, $L \in \{4, 6, 8, 10, 12\}$, 13 values $W \in [14.0, 19.0]$ ($N_D = 65$), 16 independent randomized streams per point (`warmup = 128`, DGKS twice-orthogonalized MGS every $q = 5$ slices, block length $p = 50$, `Lx_total` $= 1.6\times 10^5$ for $L=4,6$; $1.28\times 10^5$ for $L=8$; $9.6\times 10^4$ for $L=10$; $6.4\times 10^4$ for $L=12$; block standard errors per `arXiv:1307.4483v4` Eq. (36)).

- **Symplectic current conservation (`tmm_symplectic.csv`):** Full $2N \times 2N$ sum rule $|\sum_{i=1}^{2N}\tilde\gamma_i| \le 4.15\times 10^{-14}$ ($L=4, q\le 5$) and $8.65\times 10^{-12}$ ($L=6, q=5$), degrading to $4.20\times 10^{-8}$ at $q=8$ — confirming why $q=5$ is required.
- **Finite-size scaling comparison (`sim_analysis.json`, Eqs. (39)–(48) of `arXiv:1307.4483v4` and Eqs. (27)–(33) of `arXiv:1805.11781`):**

| Model | $L$ range | $N_D$ | $N_P$ | dof | $\chi^2$ | $p$ ($p_{\mathrm{boot}}$) | $W_c$ | $\Gamma_c$ | $\nu$ | $y$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Naive 1-param ($m_1=2, n_1=3$) | $4\text{--}12$ | 65 | 7 | 58 | **91.0271** | **0.0036** | 16.395 | 1.686 | 1.571 | — |
| 1-param ($m_1=2, n_1=3$) | $6\text{--}12$ | 52 | 7 | 45 | 56.1137 | 0.1239 | 16.525 | 1.723 | 1.623 | — |
| 1-param ($m_1=2, n_1=3$) | $8\text{--}12$ | 39 | 7 | 32 | 40.1935 | 0.1516 | 16.686 | 1.774 | 1.612 | — |
| **Irrel. corr. ($m_1=2, m_2=0, n_1=3, n_2=1$)** | **$4\text{--}12$** | **65** | **12** | **53** | **64.0952** | **0.1414 (0.1740)** | **16.773** | **1.844** | **1.544** | **$-0.918$** |

Adding the single leading irrelevant scaling variable reduces $\chi^2$ by $\Delta\chi^2 = 26.93$ (5 dof), restoring goodness of fit from $p = 0.0036$ to $p_{\mathrm{boot}} = 0.1740$ (500/500 converged parametric bootstrap draws). Bootstrap 95% confidence intervals are $\nu \in [1.175, 2.252]$, $W_c \in [16.491, 17.441]$, $\Gamma_c \in [1.715, 4.972]$, $y \in [-5.126, -0.050]$ — honestly illustrating why precision determination of $\nu = 1.572 \pm 0.003$ and $y \approx -3.3$ requires much larger $L$ (`arXiv:1307.4483v4` used $L$ up to 24 at $0.1\%$; `arXiv:1805.11781` used $L$ up to 64).

### 5.2 Breakdown of Single-Parameter Scaling in Complex-Energy TMM ($E = i\eta$)

Running $L \in \{6, 8, 10\}$, $W \in \{14.5, 15.5, 16.0, 16.5, 17.0, 17.5, 18.5\}$ (`tmm_absorption.csv`):

| $\eta$ | Crossing $W_{6,8}$ / $W_{8,10}$ | $\Gamma(W=16.5)$ ($L=6,8,10$) | $\Gamma/L$ at $W=16.5$ (spread across all $W$) | 1-param FSS $\chi^2$ (dof=16) | $p$ | Fit status |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 0.000 | 15.93 / 16.56 | 1.709, 1.734, 1.731 | 0.285, 0.217, 0.173 (42.3%–63.8%) | 10.015 | 0.8659 | Valid crossing ($\hat{W}_c = 16.338$, $\hat{\nu} = 1.630$) |
| 0.005 | none / none | 1.833, 1.995, 2.182 | 0.306, 0.249, 0.218 (30.7%–37.3%) | 39.925 | 0.00080 | Rejected (no crossing; params uninterpreted) |
| 0.020 | none / none | 2.131, 2.541, 2.970 | 0.355, 0.318, 0.297 (16.7%–18.5%) | 91.820 | $<10^{-10}$ | Rejected (no crossing; params uninterpreted) |
| 0.060 | none / none | 2.673, 3.370, 4.079 | 0.446, 0.421, 0.408 (7.5%–9.4%) | 80.920 | $<10^{-10}$ | Rejected (no crossing; params uninterpreted) |
| 0.150 | none / none | 3.441, 4.447, 5.478 | 0.573, 0.556, 0.548 (4.2%–5.0%) | 54.458 | $4.0\times 10^{-6}$ | Rejected (no crossing; $W_c$ undetermined) |

Even $\eta = 0.005$ removes the size crossing and drives the 1-parameter FSS $\chi^2$ from $10.015$ to $39.925$ ($p = 0.00080$), and all four $\eta > 0$ fits are strongly rejected; accordingly, **no fitted exponents or critical disorders for $\eta > 0$ are retained or interpreted as critical parameters** (withdrawing our earlier `revision-1` statement referencing $\eta = 0.15$ and mean-field scaling). In particular, at $\eta = 0.15$, profile optimization fixing $W_c \in \{10^{-6}, 10^{-5}, 10^{-4}, 10^{-3}\}$ (versus $W_c \approx 16.34$ at $\eta = 0$) leaves the fit essentially unchanged ($\chi^2 = 54.4576$ to $54.4589$, dof $= 17$, $p = 8.37\times 10^{-6}$), while $\Gamma/L$ is nearly independent of $L$ (relative spread $4.2\%\text{--}5.0\%$ across all seven $W$ values, versus $42.3\%\text{--}63.8\%$ at $\eta = 0$). Thus $W_c$ is undetermined and any unconstrained power-law fit near unity merely reflects bulk linear growth $\Gamma \propto L$ from the imaginary energy rather than a critical exponent.

### 5.3 Exact Fisher–Lee RGF Landauer Transmission (`rgf_summary.csv`)

Cubic samples $L = 6$ ($n_{\mathrm{prop}} = 18$, 400 realizations) and $L = 8$ ($n_{\mathrm{prop}} = 38$, 200 realizations) with exact retarded self-energies, achieving max unitarity error $|T_a + R_a - 1| \le 9.99\times 10^{-15}$:
- At $W = 6.0$: $\langle g\rangle$ grows $3.753 \to 5.559$ (diffusive); at $W = 16.54$: $\langle g\rangle = 0.339 \to 0.350$ (scale-invariant critical fixed point, inside `2408` Table I's $[0.23, 0.40]$); at $W = 20.0$: $\langle g\rangle$ shrinks $0.157 \to 0.127$ (localized).
- $\operatorname{Var}(s_a)$ tracks the diagrammatic prediction $2/(3\langle g\rangle)$ closely near criticality ($L=8, W=16.54$: $1.952$ vs. $1.906$; $L=8, W=13.0$: $0.744$ vs. $0.711$) and departs in the deeply localized regime ($L=6, W=24.0$: $7.501$ vs. $10.316$), qualitatively matching `arXiv:2408.04853v1` Fig. 4.

### 5.4 Exact Diagonalization: $\langle\tilde{r}\rangle$, $P(s)$, and Multifractal $D_2$ (`ed_summary.csv`)

Householder tridiagonalization + implicit QL on $L = 6$ (160 realizations) and $L = 8$ (48 realizations), central 40% of the spectrum, max eigenresidual $\|Hv - \lambda v\|_2/\|H\|_F \le 1.19\times 10^{-16}$:

| $W$ | $\langle\tilde{r}\rangle_{L=6}$ | $\langle\tilde{r}\rangle_{L=8}$ | $\langle I_2\rangle_{L=6}$ | $\langle I_2\rangle_{L=8}$ | $D_{2,\mathrm{eff}}^{(6,8)}$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 6.0 | $0.5344 \pm 0.0023$ | $0.5387 \pm 0.0024$ | 0.016905 | 0.007557 | 2.7986 |
| 10.0 | $0.5294 \pm 0.0027$ | $0.5323 \pm 0.0028$ | 0.028999 | 0.014605 | 2.3842 |
| 14.0 | $0.5247 \pm 0.0025$ | $0.5239 \pm 0.0030$ | 0.058715 | 0.035088 | 1.7896 |
| **16.54** | **$0.5120 \pm 0.0029$** | **$0.5136 \pm 0.0037$** | **0.086791** | **0.062196** | **1.1582** |
| 20.0 | $0.4943 \pm 0.0027$ | $0.4978 \pm 0.0028$ | 0.141742 | 0.110203 | 0.8749 |
| 25.0 | $0.4641 \pm 0.0026$ | $0.4601 \pm 0.0033$ | 0.230147 | 0.203822 | 0.4222 |
| 32.0 | $0.4415 \pm 0.0024$ | $0.4189 \pm 0.0028$ | 0.351877 | 0.328951 | 0.2342 |

The spacing ratio transitions smoothly from GOE ($\approx 0.536$ / $0.531$) at $W = 6$ through a scale-invariant critical value $\approx 0.513$ at $W = 16.54$ toward Poisson ($0.3863$) at $W = 32$, while $D_{2,\mathrm{eff}}$ crosses from $2.80 \to 3$ (extended) through $1.16$ (critical multifractal) down to $0.23 \to 0$ (localized).

---

## 6. Primary-Source Audit Summary & Honest Limitations

`data/primary_sources_audit.json` splits every audited claim strictly into `checked_by_calculation` (9 numeric entries, cross-checked live in `verify.py`) and `manual_reading_only` (6 qualitative entries), with **zero** hardcoded `verified`/`confirmed` booleans. All printed equation numbers cited here were visually confirmed on Ghostscript-rendered PDF pages of `arXiv:2606.04897v1`, `arXiv:2408.04853v1`, `arXiv:1805.11781`, and `arXiv:1307.4483v4`.

**Open gaps:** PC-2059 cannot be closed until an experimental microwave campaign measures $w^2(t, L; \phi)$ (and/or coherent transmission statistics $P(s_a)$, $\langle\tilde{r}\rangle$) across multiple distinct filling fractions ($K_{\mathrm{uniq}} \ge 3$ for algebraic identifiability, with sample count, spacing, and precision targets set by a full power calculation accounting for finite sizes, irrelevant corrections, absorption, and correlated errors) on a single fixed-morphology family with independently measured $\phi_{\mathrm{true}}$ and independent $w_0$ / horn-depth calibration. The 3D Anderson lattice model establishes universal 3D orthogonal critical scaling benchmarks, not a microscopic Maxwell simulation of irregular aluminum particles.
