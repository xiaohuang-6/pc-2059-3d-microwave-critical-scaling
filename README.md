# PC-2059: Experimental Critical Scaling of 3D Microwave Anderson Localization in Disordered Metal Aggregates

Independent **partial result** toward Physics Commons problem **PC-2059** (`PC-002059`), strictly scoped to the question:

> *"Can the data identify a critical filling fraction and a size-scaling law for the divergence of the localization length as that fraction is approached?"*

**Direct answer:** **No** — the currently published experimental dataset in `arXiv:2606.04897v1` reports only **two** filling fractions with **incommensurate scatterer morphologies** ($\phi = 15\%$ machined Al flakes mixed with polystyrene spheres vs. $\phi = 60\%$ irregular Al particles) and prints a placeholder data DOI (`10.1000.dataset-DOI`, Ref. 41). A 3-parameter critical power law $\xi(\phi) = \xi_0(\phi - \phi_c)^{-\nu}$ has rank-1 Fisher information from a single localized filling fraction and is therefore structurally unidentifiable.

Beyond this non-identifiability proof, this repository provides:

1. **Certified analytics & experimental design (`data/analytic_certificates.json`):**
   - Exact Laurent expansion of `arXiv:2606.04897v1` SM Eq. (S4) around $k\ell = 1^-$ proving $\nu_{\mathrm{SCT}} = 1$ (leading residue $3/2$), contrasted against 3D orthogonal $\nu = 1.572 \pm 0.003$ (`arXiv:1805.11781` Eq. (34)).
   - Exact Fisher-information rank proof (Rolle's theorem on $c_0 + c_1/x - c_2\ln x$) and local asymptotic Cramér–Rao lower bounds ($\sigma_{\nu,\mathrm{CRLB}}/\sigma_{\ln\xi}$, $\sigma_{\phi_c,\mathrm{CRLB}}/\sigma_{\ln\xi}$, $\rho(\hat\phi_c,\hat\nu)$) for a specified independent log-normal likelihood ($K = 1, 3, 4, 5, 6, 8$), with no unsupported minimum sample count or significance claims lacking a power calculation.
   - Exact absorption-masking local logarithmic derivative identity $\nu_{\mathrm{eff}}(\phi; L_a) = \nu / (1 + \xi(\phi)/L_a)$, decreasing continuously from $\nu$ to $0$ (passing through $\nu_{\mathrm{eff}} = 1.000$ only at the single substantial-absorption point $\xi/L_a = 0.572$, $L_a \approx 1.75\,\xi$, not a mean-field plateau).
   - Exact cumulants ($\kappa_1 = 1$, $\kappa_2 = 2/(3g)$, $\kappa_3 = 16/(15g^2)$, $\kappa_4 = 96/(35g^3)$) of `arXiv:2408.04853v1` Eqs. (4)–(5), exact root $g_c = 0.255001$ of `arXiv:2203.02842v2`'s $\beta(g) = 2 - (1+g)\ln(1+1/g) = 0$, 80-dps `mpmath.iv` certificates for Atas et al. (`arXiv:1212.5611`) level-spacing ratios, and exact SI Drude-Al skin depths / surface resistances at $f_0 = 22.25\,\mathrm{GHz}$.

2. **Exact vector-PDF reanalysis & cross-paper phase diagram (`data/experimental_datasets.json`):**
   - Sub-`0.0004 cm²` vector extraction of all 5 experimental points (Fig. 4A) and 5 FDTD PEC points (Fig. 4B) from `arXiv:2606.04897v1`.
   - **Detection-plane sensitivity test** on Fig. 4A (without $\chi^2$ $p$-values, since bar definitions and inter-$L$ covariance are unspecified): explains how surface flux (Eq. (2) / SM Eq. (S11), $-\xi^2/2$ offset) and interior energy density (SM Eq. (S12), $+\xi^2$ offset) differ and why $w_0$, $z_{\mathrm{shift}}$, and Eq. (2) vs. (S12) shift the exact same affine intercept $c$. Shifting $z_{\mathrm{det}}$ from $L$ to $L - 1.5\,\mathrm{cm}$ reduces $S_w$ from `8.422` (RMS `0.703 cm²`) to `1.597` (`0.289 cm²`, Eq. (2)) or `1.622` (`0.330 cm²`, SM Eq. (S12)), shifting $\hat\xi$ from `0.557 cm` to `0.711–0.833 cm`.
   - Opposite-sign residual tilt in Fig. 4B (`Sw = 10.621`, `eta = -0.377` vs. `+0.763` in Fig. 4A; `Sw = 2.083` after dropping $L = 5, 6\,\mathrm{cm}$).
   - Conditional packing audit limited to **comparable overlapping-PEC-sphere ensembles within $f \in [0.48, 0.67]$**, distinguishing pulse centers ($kr_0$) from mobility edges ($k_c r$), comparing `2203` $r = 50\,\mathrm{nm}$ with `2408` Table I's $f = 55\%$ row (`ratio = 1.0985`) and identifying the $r = 25\,\mathrm{nm}$ reference at $f = 48\%$ (`ratio = 2.197` vs. row, `2.230` vs. WLS), excluding non-comparable `2606` Exp Al and `2203` Fig. 4e defective Al, avoiding out-of-range $f_0 = 0.9163$ extrapolation, and stating explicit linearity/uncertainty assumptions (with quadratic sensitivity check).

3. **Zero-dependency C++17 OpenMP 3D Anderson simulation (`anderson3d_fss.cpp`, `data/sim_analysis.json`):**
   - Quasi-1D transfer-matrix method (Slevin–Ohtsuki QR with DGKS reorthogonalization & stationary $Q_0$ randomization), full $2N \times 2N$ symplectic sum-rule check, complex-energy ($E = i\eta$) absorption-masking breakdown test, exact Fisher–Lee recursive Green's function Landauer transmission ($g$, $T_a$, $\mathrm{Var}(s_a)$, $I_2$, $P(\ln s_a)$, $P(\ln g)$), and exact Householder+QL diagonalization ($\langle\tilde r\rangle$, unfolded $P(s)$, IPR $I_2(\psi)$, effective $D_2$).
   - Slevin–Ohtsuki irrelevant-correction finite-size scaling (`arXiv:1307.4483v4` Eqs. (38)–(48)) vs. naive 1-parameter scaling, with 500-draw parametric bootstrap goodness-of-fit $p$ and 95% confidence intervals.

4. **Strict primary-source audit (`data/primary_sources_audit.json`):**
   - Split strictly into `checked_by_calculation` vs. `manual_reading_only`, with zero hardcoded verification booleans.

5. **Disjointness from `PC-1232` (`#11087`):**
   - Does not repeat `PC-1232`'s dielectric absorption-dichotomy theorems, `4u^2/(2u+1)` flux PR identity, `E_1` Jensen bound, Cobus SM Eq. (S4) derivation, ADE-Yee FDTD benchmark, Zenodo `20937859` reanalysis, `2203` CGS audit, or `2408` Table I `+` / Eq. (3) extra `r` / Bevington `2x` audit.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Requires `Python 3.13` (`numpy`, `scipy`, `sympy`, `mpmath`) and `g++` (C++17 with OpenMP). `python3 -O` is explicitly refused (exit code `2`). `verify.py` verifies `manifest.json` SHA-256 digests, recomputes every analytic certificate, vector-PDF fit, FSS summary, and primary-source audit check, compiles and runs `anderson3d_fss.cpp --mode check` deterministically, and executes an isolated tamper-rejection test suite (use `--run-tamper`).

## Files

- `proof.md` — full analytical proofs, reanalysis tables, C++17 numerical results, and honest scope limits
- `anderson3d_fss.cpp` — zero-dependency C++17 OpenMP simulator (`tmm`, `tmm_symp`, `tmm_abs`, `rgf`, `ed`, `check`)
- `verify.py` / `verify.sh` — self-contained verifier, tamper suite, and canonical `SUMMARY_JSON` emitter
- `data/` — JSON certificates, extracted/verbatim datasets, primary-source audit, and C++17 CSV outputs
- `log.md` — concise work log of catches, failed attempts, and corrections
- `check_output.txt` — canonical stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `manifest.json` — SHA-256 integrity manifest (`pc-manifest/1`)
- `trace/events.jsonl` — redacted `pc-trace/1` research and verification trajectory

## License

Text and data: CC BY 4.0. Code: Apache-2.0. No third-party PDFs or `.tex` sources are redistributed.
