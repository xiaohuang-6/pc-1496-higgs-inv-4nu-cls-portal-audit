# Proof and Certified Numerical Results — PC-1496

**Problem:** [PC-1496](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1496) — *An excess of invisible decays of the 125 GeV Higgs boson* (*"Is the fraction of invisible Higgs decays larger than the neutrino prediction?"*).

**Status:** Strictly a **partial result**. Neither direct nor simultaneous shared-coupling direct+indirect LHC fits detect a statistically significant excess above the Standard Model prediction $\mathcal{B}(H \to ZZ^* \to 4\nu) \approx 0.11\%$, nor can current data probe BSM invisible contributions below $\sim 5\%$–$9\%$.

## What Changed in Revision 2 (Direct Response to Review)

Revision 2 resolves both review points thoroughly and candidly:

1. **Withdrawal of spurious Revision 1 combination claims & exact Gfitter-alone attribution:** Gfitter `arXiv:2607.09861v1` Sec. 3.5 already reports $\mathcal{B}_{i+u} < 0.07$ ($|\kappa_V| < 1$), and our own digitized Fig. 10 curves give `0.0638` (95% CL) / **`0.0530`** (90% CL) for $|\kappa_V|\le 1$, and `0.0844` / **`0.0714`** for `resolved` (`3 TeV`). Revision 1's pre-profiled `0.0692` / `0.0610` ($|\kappa_V|\le 1$) and `0.0718` (`resolved` 90%) were **weaker** than Gfitter alone because the direct Run 1+2 mild excess ($\hat{\mathcal{B}} = +0.059$) shifts the posterior upward from zero. We **explicitly withdraw** Revision 1's claim that the `24.6%–36.6%` Higgs-portal DM tightening came from our combination, and withdraw the claim that `resolved 8.02%` beat Gfitter's `8.44%`. (The superseded pre-profiled arrays remain in `data/certificates.json` under `superseded_preprofiled_*` solely for audit traceability.)
2. **Simultaneous single-likelihood fit with shared coupling modifiers ($\kappa_V, \kappa_g, \kappa_t, \dots$):** Instead of adding SM-coupling direct NLLs to a pre-profiled Gfitter curve, we construct one joint likelihood combining:
   - `31` correlated CMS `2602.18611` (`HIG-21-018`, HEPData `ins3123082`) and `24` correlated ATLAS `2207.00092` (HEPData `ins2104706`, `tH_yy` dropped to match Gfitter) visible Higgs production$\times$decay signal strengths (`55` total; `11` `WW`/`ZZ` channels for `bosonic`; zero $H\to\mathrm{inv}$ channels),
   - Gfitter `2607.09861v1` Eq. (19) oblique $(S, T)|_{U=0}$ EWPO constraint,
   - Direct `ATLAS 2301.10731v2` + `CMS 2303.01214v2` $H\to\mathrm{inv}$ NLLs whose signal rates are scaled dynamically by $(w_V\kappa_V^2 + w_g\kappa_g^2 + w_t\kappa_t^2)\mathcal{B}_{\mathrm{inv}}$ (using both the `2` official correlated experiment NLLs with IVW weights and the `10` individual channels under both `PURE` and `MIXED` tag compositions), profiling free $\mathcal{B}_{\mathrm{undet}} \ge 0$ at every $\mathcal{B}_{\mathrm{inv}}$ point.
   This directly captures the gluon and top coupling shifts absent from a `4%` $\kappa_V$/theory/luminosity nuisance check: at the `general_3TeV` best fit, $\kappa_g = 0.945$ and $\kappa_t = 0.921$ (`-10.8%` and `-15.2%` in `ggH`/`ttH` direct signal rates relative to SM $\kappa = 1$).
3. **Clear apples-to-apples attribution of genuine gains vs. non-gains:**
   - *Genuine improvement over both inputs:* **`bosonic_3TeV`** (`ind-only 0.1990`, `direct 0.1060` $\to$ **`0.0965`** `2-off` / `0.0975` `10-ch`) and **`general_3TeV`** (`ind-only 0.1425`, `direct 0.1060` $\to$ **`0.0945`** `2-off` / **`0.0910`** `10-ch`; scalar `50 GeV` DM **`4.70e-46`** / **`4.49e-46 cm^2`**, `-31.7%` / `-34.8%` vs `ind-only` and `-12.5%` / `-16.4%` vs `direct`).
   - *No tightening / weaker than indirect alone:* **`resolved_3TeV`** (`0.0755` / `0.0675` vs `ind-only 0.0755` / `0.0630`) and **`|\kappa_V|\le 1` `resolved`** (`0.0685` / `0.0600` vs `ind-only 0.0615` / `0.0505` and Gfitter alone `0.0638` / `0.0530`).
4. **Independent pure-Python verification (`verify.py`, `A19`, `41/41` tamper tests):** `verify.py` (zero `scipy` dependency) validates `data/visible_higgs_hepdata.json`, inverts the covariance matrices from scratch, recomputes $\chi^2_{\min}$, $\chi^2(0)$, $Z_0$, `Bayes95`, and `Bayes90`, asserts Gfitter alone $|\kappa_V|\le 1$ is strictly tighter than joint $|\kappa_V|\le 1$ (preventing regression to Revision 1's overclaim), asserts `general_3TeV` genuine tightening, and evaluates **`A19`** (`19` total checks, `2` genuine PDG discrepancies, `4` notes, `6` manual).

---

## Theorem 1 — First-Principles SM $H \to ZZ^* \to 4\nu$ Partial Width, Pauli Interference, and Scheme Equivalence

### 1.1 Exact Matrix Element and Identical-Flavor Pauli Interference

From the Standard Model electroweak Lagrangian in the $G_\mu$ input scheme ($v = (\sqrt{2} G_F)^{-1/2} = 246.2196\,\mathrm{GeV}$), the tree-level vertices are $H Z^\mu Z^\nu \to i(2 m_Z^2 / v) g^{\mu\nu}$ and $Z^\mu \bar{\nu}_\ell \nu_\ell \to -i(m_Z/v)\gamma^\mu P_L$, where $P_L = \frac{1}{2}(1 - \gamma_5)$. Because the outgoing neutrinos are treated as massless, the longitudinal $q_\mu q_\nu / m_Z^2$ terms in the unitary-gauge $Z$ propagator vanish identically upon contraction with $\bar{u}_L(p_i)\gamma^\mu v_L(p_j)$, rendering the tree amplitude strictly gauge-invariant.

For $H(P) \to \nu(p_1)\bar{\nu}(p_2)\nu(p_3)\bar{\nu}(p_4)$ with propagator denominator $D(s)$ and $c = 2 m_Z^4 / v^3$:

- **Direct amplitude** $\mathcal{M}_1$ pairs $(1,2)$ and $(3,4)$. By the chiral Fierz identity $\langle 1|\gamma_\mu|2]\langle 3|\gamma^\mu|4] = 2\langle 13\rangle[42]$, its spin-summed square is:
  $$|\mathcal{M}_1|^2 = \frac{4 c^2\, s_{13} s_{24}}{|D(s_{12})|^2 |D(s_{34})|^2}, \qquad s_{ij} = 2 p_i\cdot p_j.$$
- **Crossed amplitude** $\mathcal{M}_2$ (for identical flavor $\nu_i\bar{\nu}_i\nu_i\bar{\nu}_i$) swaps $p_1 \leftrightarrow p_3$ with an overall Fermi-statistics minus sign. Because $\langle 31\rangle = -\langle 13\rangle$, the two minus signs cancel identically, so $\mathcal{M}_1$ and $\mathcal{M}_2$ share the **exact same spinor factor** $\langle 13\rangle[42]$:
  $$2\,\mathrm{Re}(\mathcal{M}_1 \mathcal{M}_2^*) = +8 c^2\, s_{13} s_{24}\,\mathrm{Re}\!\left(\frac{1}{D(s_{12}) D(s_{34}) D(s_{14})^* D(s_{32})^*}\right).$$

**Symbolic certification (`scripts/compute_all.py` and independently in `verify.py`):** Explicit $4\times 4$ Weyl-basis Dirac traces evaluated on three independent exact rational massless 4-momentum configurations verify identically:
- $\mathrm{Tr}[\not{p}_1\gamma_\mu P_L\not{p}_2\gamma_\nu P_L]\mathrm{Tr}[\not{p}_3\gamma^\mu P_L\not{p}_4\gamma^\nu P_L] = 4 s_{13} s_{24}$,
- $-\mathrm{Tr}[\not{p}_1\gamma_\mu P_L\not{p}_2\gamma_\nu P_L\not{p}_3\gamma^\mu P_L\not{p}_4\gamma^\nu P_L] = +4 s_{13} s_{24}$ (ratio $= +1$, strictly constructive interference).

### 1.2 Exact 2D Double-Off-Shell Formula and Keung–Marciano NWA

There are $3$ unordered distinct-flavor final states (symmetry factor $1$) and $3$ identical-flavor final states (symmetry factor $1/4$). Summing the non-interference parts yields weight $3(1) + 3\cdot\frac{1}{4}(1+1) = \frac{9}{2}$, while the interference term carries weight $3\cdot\frac{1}{4}\cdot 2 = \frac{3}{2}$ (so identical-flavor channels contribute $\frac{1}{3}$ of the non-interference rate).

Averaging $4 s_{13} s_{24}$ over the two $Z^*$ decay angles yields $\frac{4}{9}(2 s_1 s_2 + (m_H^2 - s_1 - s_2)^2/4) = \frac{1}{9}(\lambda(m_H^2, s_1, s_2) + 12 s_1 s_2)$ (SymPy residual $= 0$). Combining with the exact 4-body phase space gives:
$$\Gamma_{4\nu}^{\mathrm{no\text{-}int}} = \frac{m_Z^8}{2048\pi^5 m_H^3 v^6}\int_{\sqrt{s_1}+\sqrt{s_2}<m_H} ds_1 ds_2\,\frac{\sqrt{\lambda(m_H^2,s_1,s_2)}\,[\lambda(m_H^2,s_1,s_2)+12 s_1 s_2]}{|D(s_1)|^2 |D(s_2)|^2}.$$

In the narrow-width approximation ($\Gamma_Z \to 0$ in the $Z^*$ propagator), this collapses to the Keung–Marciano formula:
$$\Gamma_{4\nu}^{\mathrm{NWA}} = \frac{G_F^2 m_Z^4 m_H}{64\pi^3}\,R(\epsilon)\,\mathrm{BR}_{\mathrm{tree}}(Z\to\mathrm{inv}), \qquad \epsilon = \frac{m_Z}{m_H},$$
where $R(\epsilon) = \frac{3(1-8\epsilon^2+20\epsilon^4)}{\sqrt{4\epsilon^2-1}}\arccos\!\frac{3\epsilon^2-1}{2\epsilon^3} - \frac{1-\epsilon^2}{2\epsilon^2}(2-13\epsilon^2+47\epsilon^4) - \frac{3}{2}(1-6\epsilon^2+4\epsilon^4)\ln\epsilon^2$. SymPy verifies $\sum_f N_c(v_f^2 + a_f^2) = 18\,\delta_Z'$ with $\delta_Z' = \frac{7}{12}-\frac{10}{9}s_W^2+\frac{40}{27}s_W^4$, and the $3\nu$ sum equals $\frac{3}{2}$ (fraction $\frac{1}{12}$, so $3/192 = 1/64$).

### 1.3 Tree-Level Running-Width $\equiv$ Complex-Mass-Scheme Identity

With $(M_Z, \Gamma_Z)$ and $\gamma_Z = \Gamma_Z / M_Z$, the running-width propagator satisfies $s - M_Z^2 + i s\gamma_Z = (1 + i\gamma_Z)(s - \mu_Z^2)$, where $\mu_Z^2 = m_{Z,p}^2 - i m_{Z,p}\Gamma_{Z,p}$ with $m_{Z,p} = M_Z/\sqrt{1+\gamma_Z^2}$ and $\Gamma_{Z,p} = \Gamma_Z/\sqrt{1+\gamma_Z^2}$. Replacing $m_Z \to \mu_Z$ in the $G_\mu$ vertices scales the numerator by $|\mu_Z^2|^4 = M_Z^8 / (1+\gamma_Z^2)^2$, canceling $(1+\gamma_Z^2)^{-2} = 0.99850382275689$ from the two denominators identically:
$$\Gamma_{4\nu}^{\mathrm{no\text{-}int}}(\mathrm{RW}) \equiv \Gamma_{4\nu}^{\mathrm{no\text{-}int}}(\mathrm{CMS}).$$
Relative to fixed-width $\mathrm{FW}(M_Z)$, the $-34\,\mathrm{MeV}$ pole-mass shift boosts the threshold rate by $\approx +0.623\%$, combining with $-0.150\%$ from $(1+\gamma_Z^2)^{-2}$ for a net $+0.473\%$ shift.

### 1.4 Certified Numerical Results ($m_H = 125.13\,\mathrm{GeV}$, $m_Z = 91.1879\,\mathrm{GeV}$, $\Gamma_Z = 2.4955\,\mathrm{GeV}$, $\Gamma_H^{\mathrm{SM}} = 4.1052\,\mathrm{MeV}$)

| Approximation / Method | $\Gamma(H\to 4\nu)$ [GeV] | $\mathcal{B}(H\to 4\nu)$ | Notes |
| --- | --- | --- | --- |
| Keung–Marciano NWA (80-dps Arb) | $3.494930 \times 10^{-6}$ | $0.08513\%$ | Matches 80-dps `mpmath` 1D integral to `9.70e-71` rel. |
| 1D NWA, finite $\Gamma_Z$ in $Z^*$ (`mpmath`) | $3.491921 \times 10^{-6}$ | $0.08506\%$ | $-0.086\%$ shift from off-shell $\Gamma_Z$ |
| 2D GL no-int, Fixed-Width (`n_gl=96` vs `192`) | $4.240553 \times 10^{-6}$ | $0.10330\%$ | Endpoint-regularized; convergence `6.14e-7` rel.; $+21.3\%$ vs NWA |
| 2D GL no-int, Running-Width | $4.260600 \times 10^{-6}$ | $0.10379\%$ | Exact `RW == CMS` to all 10 printed digits |
| 2D GL no-int, Complex-Mass Scheme | $4.260600 \times 10^{-6}$ | $0.10379\%$ | $+0.473\%$ above $\mathrm{FW}(M_Z)$ |
| 4-body Pauli int., `FW Halton` ($2\times 10^6$) | $+2.8057 \times 10^{-7} \pm 4.61\times 10^{-9}$ | $+6.617\%$ of no-int | `2,000,000/2,000,000` accepted (2-channel MIS) |
| 4-body Pauli int., `FW xoshiro` ($2\times 10^6$) | $+2.8247 \times 10^{-7} \pm 4.72\times 10^{-9}$ | $+6.611\%$ of no-int | Independent seed cross-check |
| 4-body Pauli int., `CM xoshiro` ($2\times 10^6$) | $+2.8267 \times 10^{-7} \pm 4.52\times 10^{-9}$ | $+6.634\%$ of GL CM | $+19.90\%$ per identical flavor channel |
| **Hybrid Exact (2D GL CM + 4-body int. CM)** | **$4.54327 \times 10^{-6} \pm 4.52\times 10^{-9}$** | **$0.11067\% \pm 0.00011\%_{\mathrm{MC}}$** | Matches Snowmass `2209.13128v2` (`0.11%`) |

**Systematic & parametric residuals:**
- **Parametric uncertainty (80-dps Arb central differences on KM NWA):** $\pm 1.703\%$ total ($\Delta\mathcal{B}_{m_H} = +1.307\times 10^{-5}$, $\Delta\mathcal{B}_{\Gamma_H} = -6.222\times 10^{-6}$, $\Delta\mathcal{B}_{\Gamma_Z} = -7.846\times 10^{-7}$, $\Delta\mathcal{B}_{m_Z} = -1.768\times 10^{-7}$).
- **EW $\rho_Z$ factor (`A11`, expected radiative correction):** Tree-level $\mathrm{BR}(Z\to\mathrm{inv}) = 0.199420$ vs PDG 2026 $0.20000 \pm 0.00055$ gives $\rho_Z = 1.002908$ (`+0.2908%`), implying $\rho_Z^2 = 1.005825$ (`+0.5825%`) on $H\to 4\nu$.
- **Full NLO EW residual (`hep-ph/0604011`):** In the $G_\mu$ scheme, residual $\mathcal{O}(\alpha)$ EW corrections to $H\to ZZ^*\to 4f$ partial widths are $+2.1\%$ to $+2.3\%$ at $M_H = 140\,\mathrm{GeV}$.
- **Neutrino-mass correction:** For $\sum m_\nu < 0.12\,\mathrm{eV}$, $\mathcal{O}(m_\nu^2/m_Z^2) \le 1.73\times 10^{-24}$.
- **Cross-channel chiral check vs. LHCHXSWG YR4 `H -> 4e` (`A9`):** Weighting our pure-LH identical-flavor $4\nu$ boost (`+19.90%`) by the $Z\to e^+e^-$ chiral interference fraction $(g_L^4 + g_R^4)/(g_L^2 + g_R^2)^2 = 0.5112$ (at $s_W^2 = 0.2312$) predicts **`+10.17%`** for $H\to 4e$, matching official YR4 $\mathrm{BR}(4e)/[\frac{1}{2}\mathrm{BR}(2e2\mu)] - 1 = +10.31\%$ with residual **`-0.13` pp**.

---

## Theorem 2 — Direct + Shared-Coupling Simultaneous Global Fit, Validation & Sensitivity Gap

### 2.1 Validation of Extracted Vector-PDF Profile Likelihoods & Unrounded HEPData (`A17`, `A18`)

All $H\to\mathrm{inv}$ curves in `data/profile_likelihoods.json` are extracted directly from CC-BY-4.0 publication ROOT vector PDFs or official HEPData JSON records. Every curve is validated against its source paper's own published statistics:

| Source / Curve | Extracted $\hat{\mathcal{B}}$ ($\pm 1\sigma$) | Extracted Limit (95% / 90%) | Published / HEPData | Residual (95%) |
| --- | --- | --- | --- | --- |
| ATLAS `2301.10731v2` Fig. 2(b) Run 1+2 | `+0.03838 (+0.03938 / -0.03882)` | `CL_s`: **`0.10657`** / **`0.09278`** | `0.107` / `0.093` | **`-0.00043`** (`-0.00022` at 90%) |
| CMS `2303.01214v2` Fig. 7(b) Run 1+2 | `+0.08100 (+0.04337 / -0.04301)` | `CL_s`: **`0.15336`** | HEPData `0.154` (paper `0.15`) | **`-0.00064`** |
| CMS `ins2637936` Brazil band (`0.084` exp) | $\hat{\mu}_{\mathrm{inf}} = +0.08295$ | $q_\mu$ vs `[0.045, 0.060, 0.084, 0.116, 0.157]` | Unrounded HEPData | max `0.86%` |
| Gfitter `2607.09861v1` Fig. 10 `bosonic` (3 TeV) | min `+0.050` | Bayes: **`0.2738`** / **`0.2318`** | `0.27` | `+0.0038` |
| Gfitter `2607.09861v1` Fig. 10 `general` (3 TeV) | min `-0.058` | Bayes: **`0.1654`** / **`0.1384`** | `0.17` | `-0.0046` |
| Gfitter `2607.09861v1` Fig. 10 `resolved` (3 TeV) | min `+0.006` | Bayes: **`0.0844`** / **`0.0714`** | `0.09` | `-0.0056` |
| Gfitter `2607.09861v1` Fig. 10 `|\kappa_V|\le 1` | flat `0` for $\mathcal{B}\le 0$ | Bayes: **`0.0638`** / **`0.0530`** | `0.07` | `-0.0062` |

(Also: `general_1TeV` = `0.1712 / 0.1434`, `resolved_1TeV` = `0.0978 / 0.0830`. Note that Gfitter `2607.09861v1` alone already sets `0.0638 / 0.0530` for $|\kappa_V|\le 1$ and `0.0844 / 0.0714` for `resolved_3TeV`, which is why Revision 1's pre-profiled `0.0692 / 0.0610` and `0.0718` did not improve on Gfitter alone.)

### 2.2 Channel-Level Combinations vs. Official Intra-Experiment Combinations

| Channel Sum vs. Official | $\hat{\mathcal{B}}$ | $\pm 1\sigma$ | $q(0)$ | $q=3.84$ hi | Bayes 95% |
| --- | --- | --- | --- | --- | --- |
| ATLAS Run 2 uncorr. sum (5 ch., Fig. 2(a)) | `+0.03700` | `+0.04160 / -0.04083` | `0.8210` | `0.11841` | `0.1096` |
| ATLAS Run 2 official Comb (Fig. 2(a)) | `+0.04214` | `+0.04290 / -0.04046` | `1.0838` | `0.12638` | `0.1170` |
| ATLAS R1+R2 uncorr. sum (Fig. 2(b)) | `+0.03700` | `+0.04020 / -0.03913` | `0.8937` | `0.11638` | `0.1078` |
| ATLAS R1+R2 official Comb (Fig. 2(b)) | `+0.03838` | `+0.03938 / -0.03882` | `0.9758` | `0.11568` | `0.1068` |
| CMS uncorr. sum (4 ch., Fig. 7(b)) | `+0.07600` | `+0.04536 / -0.03959` | `3.5725` | `0.16308` | `0.1508` |
| CMS official Comb (Fig. 7(b)) | `+0.08100` | `+0.04337 / -0.04301` | `3.5747` | `0.16632` | `0.1566` |
| All 10 channels uncorr. sum (SM $\kappa=1$) | `+0.05050` | `+0.03216 / -0.02508` | `3.5878` | `0.11051` | `0.1020` |

### 2.3 Direct Run 1+2 Profile-Likelihood Combination (`ATLAS 2301` + `CMS 2303`, SM $\kappa=1$)

- **Best fit ($\rho=0$):** $\hat{\mathcal{B}} = \mathbf{+0.05900^{+0.02789}_{-0.02996}}$ (two-sided 95% `[+0.00147, +0.11490]`).
- **Limits:** `CL_s` 95% obs = **`0.10597`** (`95.8×` SM $4\nu$), `CL_s` 95% exp (unrounded `0.077`, `0.084`) = **`0.05676`** (`-26.3%` below ATLAS, `-32.4%` below CMS), `CL_s` 90% obs = **`0.09542`**, Bayes 95% ($\mathcal{B}\ge 0$) = `0.10620`.
- **Excess significance:** $q(0) = 4.0130 \implies Z_0 = \mathbf{2.0033\sigma}$ (vs. `2.0927σ` from rounded Gaussian), $q(\mathcal{B}_{4\nu}^{\mathrm{SM}}) = 3.8836 \implies Z_{\mathrm{SM}} = \mathbf{1.9707\sigma}$, $p_0 = \mathbf{0.02438}$. Exact LRT ATLAS–CMS compatibility: $q_A + q_C = 0.5375$ (`0.733σ`, $p = 0.464$).
- **Multiplicative shared theory/luminosity nuisance profiling** ($f_{\mathrm{th}} = 2.2\%$–$5.0\%$): leaves $Z_0 = 2.0033\sigma$ strictly invariant and moves `UL95_obs` by `+0.00016` to `+0.00088` (`0.10613`–`0.10685`, vs. `0.11503` for extreme additive $\rho = 0.5$). Note this `f_th` scan covers normalization/luminosity only, **not** $\kappa_g$ and $\kappa_t$ variation — addressed directly in Section 2.4.

### 2.4 Simultaneous Single-Likelihood Shared-Coupling Global Fit

In `data/visible_higgs_hepdata.json` and `scripts/compute_all.py` (`theorem2_shared_coupling_fit`), we construct one simultaneous objective without any pre-profiled curve addition:
$$\chi^2_{\mathrm{glob}}(\mathcal{B}_{\mathrm{inv}}, \mathcal{B}_{\mathrm{undet}}, \vec{\kappa}) = \chi^2_{\mathrm{CMS\,31}}(\vec{\kappa}, \mathcal{B}_{i+u}) + \chi^2_{\mathrm{ATLAS\,24}}(\vec{\kappa}, \mathcal{B}_{i+u}) + \chi^2_{\mathrm{EWPO}(S,T)}(\kappa_V; \widetilde{\Lambda}) + \sum_{c} q_c\!\left(\mu_c^{\mathrm{eff}}(\vec{\kappa})\,\mathcal{B}_{\mathrm{inv}}\right),$$
where $\mathcal{B}_{i+u} = \mathcal{B}_{\mathrm{inv}} + \mathcal{B}_{\mathrm{undet}}$ ($\mathcal{B}_{\mathrm{undet}} \ge 0$ profiled free at every point; best-fit $\hat{\mathcal{B}}_{\mathrm{undet}} = 0.000$ in all models), $\kappa_H^2 = \kappa_{H,\mathrm{vis}}^2 / (1 - \mathcal{B}_{i+u})$ with exact LHCHXSWG YR4 SM branching fractions at $m_H = 125.13\,\mathrm{GeV}$ (keeping the tiny `0.00024` remainder SM-fixed, and setting $\kappa_c = \kappa_t$ in `general`), and $\mu_c^{\mathrm{eff}}(\vec{\kappa}) = w_V^c \kappa_V^2 + w_g^c \kappa_g^2 + w_t^c \kappa_t^2$.

**Input validation (zero direct $H\to\mathrm{inv}$):**
- Visible covariance matrices: CMS `31×31` positive-definite (`min_eig = 8.81e-3`, `max_eig = 3.34e+1`); ATLAS `25×25` positive-definite (`min_eig = 9.25e-3`, `max_eig = 1.45e+1`, `r_tH_yy` dropped to match Gfitter). Symmetrized errors follow Gfitter Sec. 3.1 (when lower error is zero, set lower = upper).
- Oblique EWPO Eq. (19) ($S|_{U=0}=0.01\pm 0.07$, $T|_{U=0}=0.02\pm 0.05$, $\rho_{ST}=+0.94$): gives $\kappa_V = 1.0064^{+0.0097}_{-0.0082}$ at $\widetilde{\Lambda}=3\,\mathrm{TeV}$ and $1.0083^{+0.0132}_{-0.0105}$ at $1\,\mathrm{TeV}$ (vs. Gfitter Eq. (20) `1.009 +0.012/-0.010`; small difference consistent with `S,T,\rho_{ST}` two-digit rounding).
- Indirect-only total width (free $\kappa_H^2$): `bosonic = 3.770 MeV` (Gfitter `4.36`), `resolved = 3.583 MeV` (Gfitter `3.78`). Remaining gap vs. Gfitter reflects our use of public `ATLAS 2207.00092` (rather than `ATLAS-CONF-2025-006`, whose HEPData matrix is unavailable), symmetrized errors, and rounded $(S,T)$.
- Dynamic IVW production weights for the `2` official correlated direct NLLs: ATLAS `2301` `{'V': 0.8676, 'g': 0.0658, 't': 0.0666}`, CMS `2303` `{'V': 0.8512, 'g': 0.0706, 't': 0.0782}` (cross-checked against all `10` individual channels with both `PURE` and `MIXED` tag fractions: `8% ggH` in VBF, `20% VBF` in Jet+MET/ggH).

**Apples-to-apples comparison (95% CL / 90% CL, free $\mathcal{B}_{\mathrm{undet}} \ge 0$; direct A+C alone = `0.1060 / 0.0954` `CL_s`, `Z_0 = 2.003σ`):**

| Model | Gfitter Fig. 10 alone (`95% / 90%`) | Our `ind-only` (`95% / 90%`) | Joint `2-off` shared-$\kappa$ (`95% / 90%`) | Joint `10-ch` pure (`95% / 90%`) | $\hat{\mathcal{B}}_{\mathrm{inv}}$ (`2-off`) | $Z_0$ (`2-off`) | $p_0$ (`2-off`) | Best-fit $(\kappa_V, \kappa_g, \kappa_t)$ (`2-off`) | Joint vs. `ind-only` / `direct` (`95%`, `2-off`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `bosonic` (`3 TeV`, 11 vis) | `0.2738 / 0.2318` | `0.1990 / 0.1635` | **`0.0965 / 0.0865`** | `0.0975 / 0.0870` | `+0.050` | `1.803σ` | `0.0357` | `(1.009, 1, 1)` | **`-51.5%` / `-8.9%`** (genuine gain) |
| **`general` (`3 TeV`, all 8 $\kappa_i$)** | `0.1654 / 0.1384` | `0.1425 / 0.1190` | **`0.0945 / 0.0845`** | **`0.0910 / 0.0810`** | `+0.050` | **`1.805σ`** | `0.0356` | **`(1.008, 0.945, 0.921)`** | **`-33.7%` / `-10.8%`** (genuine gain) |
| `|\kappa_V|\le 1` `general` (no EWPO) | — | `0.1345 / 0.1110` | **`0.0935 / 0.0840`** | `0.0905 / 0.0805` | `+0.050` | `1.734σ` | `0.0415` | `(1.000, 0.940, 0.919)` | **`-30.5%` / `-11.8%`** (genuine gain) |
| `resolved` (`3 TeV`, $\kappa_V,\kappa_F$) | `0.0844 / 0.0714` | `0.0755 / 0.0630` | `0.0755 / 0.0675` | `0.0730 / 0.0650` | `+0.035` | `1.525σ` | `0.0637` | `(1.011, 0.923, 0.923)` | `0.0%` at 95%, **`+7.1%` weaker at 90%** |
| `resolved` (`1 TeV`, $\kappa_V,\kappa_F$) | `0.0978 / 0.0830` | — | `0.0790 / 0.0705` | — | `+0.040` | `1.631σ` | `0.0514` | `(1.016, 0.927, 0.927)` | (cutoff check) |
| `|\kappa_V|\le 1` `resolved` (no EWPO) | **`0.0638 / 0.0530`** | **`0.0615 / 0.0505`** | `0.0685 / 0.0600` | `0.0660 / 0.0580` | `+0.030` | `1.228σ` | `0.1097` | `(1.000, 0.915, 0.915)` | **`+11.4%` / `+18.8%` weaker vs `ind-only`** |

**Additional checks:**
- Full `general_3TeV` (`2-off`) remaining best-fit couplings: $\kappa_b = 0.906$, $\kappa_\tau = 0.907$, $\kappa_\gamma = 1.034$, $\kappa_\mu = 1.062$, $\kappa_{Z\gamma} = 1.396$ (`chi2_min = 52.98`, `chi2(0) = 56.24`, $\mathcal{B}_{95}/\mathcal{B}_{4\nu}^{\mathrm{SM}} = 85.4\times$).
- **`PURE` vs. `MIXED` 10-channel tag robustness (`A19`):** `general_3TeV` gives `0.0910 / 0.0810` (`PURE`) vs `0.0910 / 0.0815` (`MIXED`, $\Delta \le 0.0005$); `resolved_3TeV` gives `0.0730 / 0.0650` (`PURE`) vs `0.0735 / 0.0650` (`MIXED`, $\Delta \le 0.0005$).
- **Comparison vs. superseded Revision 1 pre-profiled values:** Revision 1's `general` `0.0968` shifts to **`0.0945`** (`2-off`) / **`0.0910`** (`10-ch`); `resolved` `0.0802` shifts to **`0.0755`** (`2-off`) — reflecting both the `ATLAS 2207` vs `ATLAS-CONF-2025-006` visible inputs and the simultaneous $\kappa_g = 0.945$, $\kappa_t = 0.921$ profiling.
- **Secondary cross-check with superseded ATLAS `2207.00092` global HEPData `Aux Fig. 24j` (`0.0479 ± 0.0410`, `CL_s` 95% = `0.1174`) + CMS `2303.01214v2`:** $\hat{\mathcal{B}} = +0.0635^{+0.0297}_{-0.0292}$, `CL_s` 95% = `0.1126`, $Z_0 = 2.142\sigma$.

**Answer to PC-1496 on current data:** There is **no** established excess above $\mathcal{B}_{4\nu}^{\mathrm{SM}} = 0.11067\%$. In the model-independent `general_3TeV` shared-coupling fit, combining direct and indirect data genuinely tightens the bound from `14.25%` (`ind-only`) and `10.60%` (`direct`) to **`9.45%`** (`2-off`, `85.4×` SM $4\nu$, $Z_0 = 1.805\sigma$, $p_0 = 0.0356$; `9.10%` `10-ch`). In the tighter `resolved` and $|\kappa_V|\le 1$ models, indirect visible-Higgs fits alone are already as tight or tighter (`6.38%` / `5.30%` from Gfitter alone; `6.15%` / `5.05%` from our `ind-only`), because the mild direct excess pulls the joint posterior upward.

### 2.5 Sensitivity Gap and Future Colliders (`A16`)

Using unrounded direct $\sigma_0 = 0.02896$ (`exp = 0.05676`), statistics-only scaling $\sigma(\mathcal{L}) \propto \mathcal{L}^{-1/2}$ requires **`2,630×`** current luminosity (95% CL, $\sigma_{\mathrm{req}} = 5.65\times 10^{-4}$), **`6,163×`** ($3\sigma$, $3.69\times 10^{-4}$), or **`17,119×`** ($5\sigma$, $2.21\times 10^{-4}$). ATLAS `2301.10731v2` Sec. 4 implies a systematic floor of $\mathcal{B}_{95}^{\mathrm{sys}} = 0.077\times\sqrt{3}/2 = \mathbf{6.67\%}$ (`60.3×` SM $4\nu$). Snowmass 2021 (`2209.13128v2` Fig. 29, p. 79) 95% CL projections vs. $\mathcal{B}_{4\nu}^{\mathrm{SM}} = 0.11067\%$: HL-LHC `2.6%` (`23.5×` SM, `0.08σ`; PDG `[194]` `1.9%`), HL-LHC+LHeC `2.3%` (`20.8×`), CEPC/FCC-ee$_{240}$/ILC$_{250}$ `0.3%` (`2.71×`, `0.72σ`), and **FCC-ee/eh/hh `0.025%` (`0.226×` SM, `8.68σ`)**.

---

## Theorem 3 — Higgs-Portal Dark-Matter Conversion & Thermal Relic Funnel

SymPy certifies exact coupling-independent ratios $\sigma_{\mathrm{SI}}^{\chi N} / \Gamma(H\to\chi\chi)$ for all four canonical EFT portals ($\mu_{\chi N} = m_\chi m_N / (m_\chi + m_N)$, $\beta_\chi = \sqrt{1 - 4 m_\chi^2/m_H^2}$, $f_N = 0.308$, $m_N = 0.938919\,\mathrm{GeV}$):

1. **Real scalar:** $\sigma_{\mathrm{SI}}/\Gamma = \frac{8 f_N^2 m_N^2 \mu^2}{v^2 m_H^3 m_S^2 \beta}$.
2. **Majorana fermion:** $\sigma_{\mathrm{SI}}/\Gamma = \frac{16 f_N^2 m_N^2 \mu^2}{v^2 m_H^5 \beta^3}$.
3. **Dirac fermion:** exact **`1/2`** of Majorana ($\Gamma_D = 2\Gamma_M$ at equal $\sigma_{\mathrm{SI}}$).
4. **Real vector:** $\sigma_{\mathrm{SI}}/\Gamma = \frac{32 f_N^2 m_N^2 \mu^2 m_V^2}{v^2 m_H^7 (1 - 4 m_V^2/m_H^2 + 12 m_V^4/m_H^4)\beta}$ (EFT requires UV completion via a dark Higgs).
5. **Pseudoscalar Majorana:** $\beta^1$ vs $\beta^3$ enhances $\Gamma$ by **`2.768×`** ($50\,\mathrm{GeV}$) and **`12.451×`** ($60\,\mathrm{GeV}$).

**90% CL real-scalar ($m_S = 50\,\mathrm{GeV}$) benchmark comparison (honest attribution):**

| Source / Fit | $\mathcal{B}_{90}$ | $\sigma_{\mathrm{SI}}^{SN}$ [$\mathrm{cm}^2$] | Attribution / Comparison |
| --- | --- | --- | --- |
| ATLAS `2301.10731v2` (`A4`) | `0.0930` | `5.22e-46` | Published benchmark (`~1e-45`; M `1 GeV`: `2.77e-47`, V `0.1 GeV`: `1.23e-54`) |
| Direct A+C NLL (`CL_s`) | `0.0954` | `5.37e-46` | Direct-only Run 1+2 |
| `general_3TeV` `ind-only` | `0.1190` | `6.87e-46` | Indirect-only (`55` vis + EWPO) |
| **Shared-$\kappa$ `general_3TeV` (`2-off`)** | **`0.0845`** | **`4.70e-46`** | **Genuine gain: `-31.7%` vs `ind-only`, `-12.5%` vs `direct`, `-10.0%` vs ATLAS** |
| Shared-$\kappa$ `general_3TeV` (`10-ch` pure) | `0.0810` | `4.49e-46` | Genuine gain: `-34.8%` vs `ind-only`, `-16.4%` vs `direct`, `-14.0%` vs ATLAS |
| Gfitter alone `resolved_3TeV` (Fig. 10) | `0.0714` | `3.91e-46` | Comes from Gfitter alone (tighter than Rev 1's `0.0718`) |
| Joint `|\kappa_V|\le 1` `resolved` (`2-off`) | `0.0600` | `3.25e-46` | **`+14.1%` weaker** than Gfitter alone below |
| **Gfitter alone `|\kappa_V|\le 1` (Fig. 10)** | **`0.0530`** | **`2.85e-46`** | **Comes from Gfitter alone (`-45.4%` vs ATLAS); NOT our combination** |

**C++17 Gondolo–Gelmini thermal relic funnel (`sv_rel_res < 8e-12`):** $\mathcal{B}_{\mathrm{inv}}^{\mathrm{relic}} = 99.5\%$ (`10 GeV`), $98.0\%$ (`40 GeV`), $31.7\%$ (`50 GeV`, excluded), $0.341\%$ (`55 GeV`, blind gap), $0.0325\%$ (`58 GeV`, below SM $4\nu$), $0.00779\%$ (`60 GeV`), $0.00206\%$ (`62 GeV`).

---

## Theorem 4 — Dynamic Primary-Source Audit (`19` Checked, `2` Genuine Source Discrepancies, `4` Notes, `6` Manual)

Every numeric field, `category`, and `discrepancy_flagged` boolean is computed dynamically in `scripts/compute_all.py` and **independently recomputed and asserted** in `verify.py`. Only genuine source/citation errors (`source_discrepancy`) increment `discrepancies_flagged`.

| ID | Category | Flag | Source & Finding |
| --- | --- | --- | --- |
| `A1` | `consistency_check` | No | `2301.10731v2` Table 1: 5 Run 2 subchannels IVW `+0.0359 ± 0.0397`, $\chi^2/\mathrm{dof} = 0.74/4$ vs `+0.04 ± 0.04`. |
| `A2` | `consistency_check` | No | `2301.10731v2` Table 1: Run 1+2 IVW `+0.0352 ± 0.0384`; Brazil band matches $q_\mu$ (`0.13%`/`0.86%`). |
| `A3` | `consistency_check` | No | `2301.10731v2` Sec. 5: Gaussian 90% CL `0.0940` vs `0.093` (exact NLL gives `0.09278`). |
| `A4` | `consistency_check` | No | `2301.10731v2` Sec. 5: reproduces `~1e-45` (S), `2e-47` (M), `1e-54` (V) $\mathrm{cm}^2$. |
| `A5` | `consistency_check` | No | `2303.01214v2` Table 9: 4 CMS tags IVW `+0.0797 ± 0.0406`, $\chi^2/\mathrm{dof} = 2.42/3$ vs `+0.08 ± 0.04`. |
| `A6` | `consistency_check` | No | `2303.01214v2` + HEPData `ins2637936`: unrounded `0.154 / 0.084` infers `+0.08295` ($\sigma_{\mathrm{eff}} = 0.04286$, matching NLL width `0.0432`). |
| `A7` | `non_gaussian_band` | No | `2201.11585v2` Sec. 0.7: $\pm 2\sigma$ Brazil band deviates `7.3%` from Gaussian $q_\mu$ (**not** a source error). |
| `A8` | `convention_difference` | No | `2608.07332v1` ($125.09$) vs `2602.18611v2` ($125.38\,\mathrm{GeV}$): expected **`+2.658%`** YR4 $m_H$ threshold shift (**not** a source error). |
| `A9` | `cross_channel_check` | No | Pure-LH $H\to 4\nu$ (`+19.90%`/id. ch.) vs YR4 $H\to 4e$ (`+10.31%`): $Z\to e^+e^-$ chiral weight **`0.5112`** predicts **`+10.17%`** (residual **`-0.13` pp**; **not** a source error). |
| `A10` | `consistency_check` | No | `2602.18611v2` Table 0.9.2: Gaussian 95% CL `0.1366`/`0.1179` consistent with `< 13%`. |
| `A11` | `ew_radiative_correction` | No | PDG 2026 `S044` vs tree $G_F$: expected universal EW $\rho_Z = +0.2908\%$ (`+0.5825%` $\rho_Z^2$ on $4\nu$; **not** a source error). |
| `A12` | `consistency_check` | No | `2607.09861v1` Secs. 3.4–3.5: $\Gamma_{H,\mathrm{tot}}$ implies `0.240`/`0.144` vs reported `0.27`/`0.17`. |
| `A13` | `consistency_check` | No | Rounded gains `22%`, `4%`, `20%` match `22.33%`, `3.75%`, `20.00%`; unrounded CMS HEPData (`0.101→0.084`) gives `16.83%`. |
| **`A14`** | **`source_discrepancy`** | **Yes** | **`rpp2026-rev-higgs-boson.pdf` Sec. 11.4.3.1 (p. 68):** labels ATLAS `<10.7% (7.7% exp)` and CMS `<15% (8% exp)` as "Run 2 results"; both include Run 1 (Run 2 alone: `11.3%/8.0%`, `16%/9%`, HEPData `15.7%/9.0%`). |
| **`A15`** | **`source_discrepancy`** | **Yes** | **`rpp2026-rev-higgs-boson.pdf` Eq. (11.21) (p. 35):** quotes CMS `[239]=2602.18611` as 95% CL `<12%, <11%`, whereas both `v1` and `v2` print `<13%, <21%` ($|\kappa_V|\le 1$) and `<13%, <25%` (off-shell) (`0.00+0.11` is 68% CL edge); also cites superseded ATLAS `[255]=2207.00092`. |
| `A16` | `consistency_check` | No | `2209.13128v2` Fig. 29 (p. 79): only FCC-hh (`0.025%`) probes below SM $4\nu$ (`0.226×`, `8.68σ`); CEPC/FCC-ee$_{240}$/ILC$_{250}$ sits at `2.71×`. |
| `A17` | `consistency_check` | No | Vector-PDF NLL validation: ATLAS `0.10657`/`0.09278` (diff `0.00043`/`0.00022`) and CMS `0.15336` vs HEPData `0.154` (diff `0.00064`). |
| `A18` | `consistency_check` | No | Gfitter `2607.09861v1` Fig. 10 validation: `0.2738, 0.1654, 0.0844, 0.0638` vs `0.27, 0.17, 0.09, 0.07` (max `|diff| = 0.0062`). |
| `A19` | `consistency_check` | No | Shared-coupling `general_3TeV` (`2-off` `0.0945`) beats both `ind-only` (`0.1425`) and `direct` (`0.1060`); `PURE` vs `MIXED` 10-ch tag diff `<= 0.0005`. |

Manual-reading-only items `M1`–`M6` are cataloged in `sources.md` and `data/certificates.json`.

---

## Honest Limitations

1. **No new collider data or RooFit workspaces:** Direct $H\to\mathrm{inv}$ profile likelihoods come from published ROOT vector PDFs (`CC BY 4.0`) and HEPData tables; full joint experimental nuisance correlation matrices between ATLAS and CMS (e.g. correlated `V+jets` theory modelling) are not published.
2. **Visible-Higgs matrix approximation vs. Gfitter `2607.09861v1`:** Our simultaneous fit uses the public `ATLAS 2207.00092` (`ins2104706`) visible-Higgs matrix rather than `ATLAS-CONF-2025-006` (whose correlation matrix is not published on HEPData), symmetrized errors (Gfitter's zero-lower-error rule), leading-log oblique $(S,T)|_{U=0}$ rounded to two digits (`+0.01±0.07`, `+0.02±0.05`, $\rho=+0.94$), and sets $\kappa_c = \kappa_t$ in `general`. This shifts our `ind-only` `resolved` bound to `0.0755` vs. Gfitter's `0.0844` (and `Gamma_H` to `3.58` vs `3.78 MeV`), so apples-to-apples combination gains are evaluated strictly against our own `ind-only` baseline rather than claiming improvement over Gfitter's `0.0844` / `0.0638`.
3. **Tree-level CM + residual EW:** `H -> 4nu` omits full NLO EW corrections (`Prophecy4f`, $\sim 2\%$), and the Gondolo–Gelmini relic scan is a leading-order anchored benchmark.
4. **No observation claim:** Even the genuine `general_3TeV` shared-coupling improvement leaves $\mathcal{B}_{95}/\mathcal{B}_{4\nu}^{\mathrm{SM}} = 85.4\times$ ($Z_0 = 1.805\sigma$); PC-1496 remains open.
