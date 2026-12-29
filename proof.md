# Proof and Certified Numerical Results — PC-1496

**Problem:** [PC-1496](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1496) — *An excess of invisible decays of the 125 GeV Higgs boson* (*"Is the fraction of invisible Higgs decays larger than the neutrino prediction?"*).

**Status:** Strictly a **partial result**. Neither direct nor joint direct+indirect LHC fits detect a statistically significant excess above the Standard Model prediction $\mathcal{B}(H \to ZZ^* \to 4\nu) \approx 0.11\%$, nor can current data probe BSM invisible contributions below $\sim 7\%$.

## What Is New in Revision 1

Compared with the initial submission (which combined ATLAS `2301.10731v2` and CMS `2303.01214v2` via a Gaussian approximation built from rounded printed summaries and reported `6` flagged discrepancies), this revision makes four concrete advances:

1. **Exact profile-likelihood & channel-level inputs (`data/profile_likelihoods.json`):** Extracts exact ROOT vector-PDF polyline curves (`CC BY 4.0`) from ATLAS `2301.10731v2` Figs. 2(a)–2(b) (5 Run 2 channels, Run 2 Comb, Run 1 Comb, Run 1+2 Comb), CMS `2303.01214v2` Fig. 7(b) (4 production channels + Combined Run 1+2) paired with unrounded HEPData `ins2637936` (`10.17182/hepdata.137761`), Gfitter 2026 `2607.09861v1` Fig. 10 (indirect EWPO + visible Higgs rates, **zero** direct $H\to\mathrm{inv}$ MET inputs), and ATLAS `2207.00092` HEPData `ins2104706` `Aux Fig. 24j`.
2. **Direct validation & corrected excess significance:** Direct ATLAS+CMS exact NLL combination shifts $Z_0$ downward from `2.093σ` to **`2.003σ`** ($Z_{\mathrm{SM}} = 1.971\sigma$, $p_0 = 0.0244$, **`+22%`** higher) and `UL95_exp` from `0.0555` to **`0.0568`** (`+2.3%`), reflecting CMS's true likelihood width (`+0.0434/-0.0430`, unrounded `exp = 0.084`). Physical multiplicative shared theory/luminosity nuisance profiling ($f_{\mathrm{th}} = 2.2\%$–$5.0\%$) leaves $Z_0 = 2.0033\sigma$ strictly invariant and moves `UL95_obs` by only `+0.00016` to `+0.00088` (vs `+0.010` in the old ad-hoc additive $\rho = 0.5$ scan). Note honestly that the model-independent direct `UL95_obs` stays `0.1060` (nearly identical to ATLAS `0.1066`).
3. **Materially tightened bounds from non-overlapping joint direct + indirect combination (`+ Gfitter 2607.09861v1`, $\mathcal{B}_{\mathrm{undet}} \ge 0$ profiled FREE):** Cuts the 95% CL upper limit from `10.60%` down to **`9.68%`** (`general`, all $\kappa_i$ free, $Z_0 = 1.80\sigma$), **`8.02%`** (`resolved`, no $|\kappa_V|\le 1$, strictly tighter than *both* direct `10.60%` and Gfitter alone `8.44%`, $Z_0 = 1.73\sigma$, $p_0 = 0.0454$), and **`6.92%`** ($|\kappa_V| \le 1$ visible Higgs rates, **`-34.7%`** below direct `10.60%`, `62.5×` SM $4\nu$, $Z_0 = 1.37\sigma$, $p_0 = 0.0909$ — reducing the mild fluctuation from `2.09σ` to `1.37σ` and tightening Higgs-portal DM SI bounds by `24.6%`–`36.6%`).
4. **Corrected audit taxonomy & complete independent verification:** Reclassifies `A7`, `A8`, `A9`, and `A11` as non-error notes (leaving **`2` genuine source discrepancies**: `A14` and `A15`), fixes `A9`'s stale note dynamically (`0.5112`, `+10.17%`), adds dynamic likelihood-validation checks `A17`–`A18` (`18` total), and upgrades `verify.py` to independently recompute all NLL combinations and all 18 audit checks, categories, and flags (`38/38` tamper tests rejected).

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

## Theorem 2 — Profile-Likelihood Combination (Direct + Joint Indirect), Validation & Sensitivity Gap

### 2.1 Validation of Extracted Vector-PDF Profile Likelihoods & Unrounded HEPData (`A17`, `A18`)

All curves in `data/profile_likelihoods.json` are extracted directly from CC-BY-4.0 publication ROOT vector PDFs (polylines calibrated to exact major tick coordinates) or official HEPData JSON records. Every curve is validated against its source paper's own published statistics:

| Source / Curve | Extracted $\hat{\mathcal{B}}$ ($\pm 1\sigma$) | Extracted Limit | Published / HEPData | Residual |
| --- | --- | --- | --- | --- |
| ATLAS `2301.10731v2` Fig. 2(b) Run 1+2 | `+0.03838 (+0.03938 / -0.03882)` | `CL_s` 95%: **`0.10657`**, 90%: **`0.09278`** | `0.107`, `0.093` | **`-0.00043`**, **`-0.00022`** |
| CMS `2303.01214v2` Fig. 7(b) Run 1+2 | `+0.08100 (+0.04337 / -0.04301)` | `CL_s` 95%: **`0.15336`** | HEPData `0.154` (paper `0.15`) | **`-0.00064`** |
| CMS `ins2637936` Brazil band (`0.084` exp) | $\hat{\mu}_{\mathrm{inf}} = +0.08295$ | $q_\mu$ vs `[0.045, 0.060, 0.084, 0.116, 0.157]` | Unrounded HEPData | max `0.86%` |
| Gfitter `2607.09861v1` Fig. 10 `bosonic` (3 TeV) | min `+0.050` | Bayes 95%: **`0.2738`** | `0.27` | `+0.0038` |
| Gfitter `2607.09861v1` Fig. 10 `general` (3 TeV) | min `-0.058` | Bayes 95%: **`0.1654`** | `0.17` | `-0.0046` |
| Gfitter `2607.09861v1` Fig. 10 `resolved` (3 TeV) | min `+0.006` | Bayes 95%: **`0.0844`** | `0.09` | `-0.0056` |
| Gfitter `2607.09861v1` Fig. 10 `|\kappa_V|\le 1` | flat `0` for $\mathcal{B}\le 0$ | Bayes 95%: **`0.0638`** | `0.07` | `-0.0062` |

(Note: CMS `2303.01214v2` Fig. 7(b) also shows why the initial rounded Gaussian summary overstated CMS's significance: its true width is `+0.0434/-0.0430`, matching unrounded HEPData `exp = 0.084`, giving $q(0) = 3.5747$, $Z_0 = \mathbf{1.891\sigma}$, rather than `2.02σ` from rounded `exp = 0.08`.)

### 2.2 Channel-Level Combinations vs. Official Intra-Experiment Combinations

Summing individual channel profile likelihoods quantifies the exact magnitude of intra-experiment systematic correlations:

| Channel Sum vs. Official | $\hat{\mathcal{B}}$ | $\pm 1\sigma$ | $q(0)$ | $q=3.84$ hi | Bayes 95% |
| --- | --- | --- | --- | --- | --- |
| ATLAS Run 2 uncorr. sum (5 ch., Fig. 2(a)) | `+0.03700` | `+0.04160 / -0.04083` | `0.8210` | `0.11841` | `0.1096` |
| ATLAS Run 2 official Comb (Fig. 2(a)) | `+0.04214` | `+0.04290 / -0.04046` | `1.0838` | `0.12638` | `0.1170` |
| ATLAS R1+R2 uncorr. sum (Fig. 2(b)) | `+0.03700` | `+0.04020 / -0.03913` | `0.8937` | `0.11638` | `0.1078` |
| ATLAS R1+R2 official Comb (Fig. 2(b)) | `+0.03838` | `+0.03938 / -0.03882` | `0.9758` | `0.11568` | `0.1068` |
| CMS uncorr. sum (4 ch., Fig. 7(b)) | `+0.07600` | `+0.04536 / -0.03959` | `3.5725` | `0.16308` | `0.1508` |
| CMS official Comb (Fig. 7(b)) | `+0.08100` | `+0.04337 / -0.04301` | `3.5747` | `0.16632` | `0.1566` |
| All 10 channels uncorr. sum (benchmark) | `+0.05050` | `+0.03216 / -0.02508` | `3.5878` | `0.11051` | `0.1020` |

Inside ATLAS Run 2, inter-channel systematic correlations shift $\hat{\mathcal{B}}$ by `+0.0051` and widen the upper 95% two-sided edge by `+0.0080` (`+6.7%`); between Run 1 and Run 2 the shift is `< 0.0014`. Inside CMS, the 4-channel sum reproduces $q(0)$ to `0.0022` and shifts $\hat{\mathcal{B}}$ by `+0.0050`.

### 2.3 Advance A — Exact Direct Run 1+2 Profile-Likelihood Combination (`ATLAS 2301` + `CMS 2303`)

Combining the non-overlapping official ATLAS `2301.10731v2` and CMS `2303.01214v2` Run 1+2 profile likelihoods (SM production, zero $\kappa_V$/EWPO assumptions):

- **Best fit ($\rho=0$):** $\hat{\mathcal{B}} = \mathbf{+0.05900^{+0.02789}_{-0.02996}}$ (7.4% wider lower error; 95% two-sided `[+0.00147, +0.11490]`).
- **Limits:** `CL_s` 95% obs = **`0.10597`** (`95.8×` SM $4\nu$), `CL_s` 95% exp (unrounded `0.077`, `0.084`) = **`0.05676`** (`-26.3%` below ATLAS, `-32.4%` below CMS; `+2.3%` wider than old rounded `0.05548`), `CL_s` 90% obs = **`0.09542`**, Bayes 95% ($\mathcal{B}\ge 0$) = `0.10620`.
- **Excess significance vs. rounded Gaussian:** $q(0) = 4.0130 \implies Z_0 = \mathbf{2.0033\sigma}$ (**`-0.0894σ`** vs old `2.0927σ`), $q(\mathcal{B}_{4\nu}^{\mathrm{SM}}) = 3.8836 \implies Z_{\mathrm{SM}} = \mathbf{1.9707\sigma}$, $p_0 = \mathbf{0.02438}$ (**`+21.9%`** higher than old `0.02000`). Exact LRT ATLAS–CMS compatibility: $q_A + q_C = 0.5375$ (`0.733σ`, $p = 0.464$).
- **Physical multiplicative shared theory/luminosity nuisance profiling** ($q_{\mathrm{joint}}(\mathcal{B}; f_{\mathrm{th}}) = \min_\theta [q_A(\mathcal{B}(1+f_{\mathrm{th}}\theta)) + q_C(\mathcal{B}(1+f_{\mathrm{th}}\theta)) + \theta^2]$):

| $f_{\mathrm{th}}$ | $\hat{\mathcal{B}}$ | $\pm 1\sigma$ | $q=3.84$ hi | `CL_s` 95% obs | $Z_0$ ($\sigma$) | $Z_{\mathrm{SM}}$ ($\sigma$) |
| --- | --- | --- | --- | --- | --- | --- |
| `0.0%` | `+0.05900` | `+0.02789 / -0.02996` | `0.11490` | `0.10597` | `2.0033` | `1.9707` |
| `2.2%` (VBF theory) | `+0.05900` | `+0.02798 / -0.02997` | `0.11509` | `0.10613` | `2.0033` | `1.9707` |
| `3.2%` (theory+lumi) | `+0.05900` | `+0.02805 / -0.02997` | `0.11533` | `0.10631` | `2.0033` | `1.9707` |
| `5.0%` (conservative) | `+0.05900` | `+0.02824 / -0.02999` | `0.11604` | `0.10685` | `2.0033` | `1.9707` |
| `10.0%` (extreme) | `+0.05900` | `+0.02923 / -0.03005` | `0.11958` | `0.10936` | `2.0033` | `1.9707` |

Because a multiplicative signal-normalization nuisance vanishes identically at $\mathcal{B} = 0$, **$Z_0$ is strictly invariant** and `UL95_obs` shifts by only `+0.00016`–`+0.00088` across $f_{\mathrm{th}} = 2.2\%$–$5.0\%$ — **10× smaller** than the `+0.0091` swing of an extreme additive correlation $\rho = 0.5$ (`0.10597 -> 0.11503`, $Z_0 = 1.571\sigma$ on exact NLL; old rounded Gaussian gave `0.10605 -> 0.11626`).

### 2.4 Advance B — Joint Direct + Indirect EWPO/Visible-Higgs Combination (`+ Gfitter 2607.09861v1`)

Verified directly in Gfitter `2607.09861v1` Sec. 2/3, **zero direct $H \to \mathrm{inv}$ MET searches enter Fig. 10** (only EWPO + visible Higgs decays $\gamma\gamma, ZZ, WW, \tau\tau, b\bar{b}, c\bar{c}, \mu\mu, Z\gamma$). Profiling over **completely free undetected branching fraction $\mathcal{B}_{\mathrm{undet}} \ge 0$** yields $q_{\mathrm{ind}}^{\mathrm{prof}}(\mathcal{B}_{\mathrm{inv}}) = \min_{u \ge \mathcal{B}_{\mathrm{inv}}} \Delta\chi^2_{\mathrm{ind}}(u)$ (for $\mathcal{B}_{\mathrm{i+u}} = \mathcal{B}_{\mathrm{inv}} + \mathcal{B}_{\mathrm{undet}}$):

| Joint Model ($\mathcal{B}_{\mathrm{undet}} \ge 0$ free) | $\hat{\mathcal{B}}_{\mathrm{inv}}$ ($\ge 0$) | $\pm 1\sigma$ | Bayes 95% (90%) | `q=2.71` / `3.84` | $Z_0$ ($\sigma$) | $Z_{\mathrm{SM}}$ ($\sigma$) | $p_0$ vs SM | $\mathcal{B}_{95}/\mathcal{B}_{4\nu}^{\mathrm{SM}}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Direct A+C only (`CL_s` 95% = `0.1060`) | `+0.0590` | `+0.0279 / -0.0300` | `0.1062` (`0.0958`) | `0.1057` / `0.1149` | `2.003` | `1.971` | `0.0244` | `96.0×` |
| A+C + `bosonic` ($\widetilde{\Lambda}=3$ TeV) | `+0.0560` | `+0.0298 / -0.0270` | `0.1044` (`0.0942`) | `0.1040` / `0.1130` | `2.003` | `1.970` | `0.0244` | `94.3×` |
| **A+C + `general` ($\widetilde{\Lambda}=3$ TeV, no $|\kappa_V|\le 1$)** | **`+0.0500`** | `+0.0280 / -0.0275` | **`0.0968`** (`0.0866`) | `0.0960` / `0.1050` | **`1.799`** | **`1.766`** | **`0.0387`** | **`87.5×`** |
| A+C + `general` ($\widetilde{\Lambda}=1$ TeV) | `+0.0500` | `+0.0286 / -0.0270` | `0.0972` (`0.0872`) | `0.0967` / `0.1055` | `1.818` | `1.784` | `0.0372` | `87.8×` |
| **A+C + `resolved` ($\widetilde{\Lambda}=3$ TeV, no $|\kappa_V|\le 1$)** | **`+0.0400`** | `+0.0245 / -0.0224` | **`0.0802`** (`0.0718`) | `0.0796` / `0.0870` | **`1.729`** | **`1.691`** | **`0.0454`** | **`72.5×`** |
| A+C + `resolved` ($\widetilde{\Lambda}=1$ TeV) | `+0.0450` | `+0.0243 / -0.0241` | `0.0856` (`0.0768`) | `0.0851` / `0.0928` | `1.821` | `1.785` | `0.0371` | `77.4×` |
| **A+C + $|\kappa_V|\le 1$ (visible rates, portal mixing)** | **`+0.0310`** | `+0.0226 / -0.0221` | **`0.0692`** (`0.0610`) | `0.0681` / `0.0752` | **`1.369`** | **`1.335`** | **`0.0909`** | **`62.5×`** |

**Key physics checks:**
- Both `general` (`0.0968` vs `0.1062` direct and `0.1654` Gfitter alone) and `resolved` (`0.0802` vs `0.1062` direct and `0.0844` Gfitter alone) **strictly beat both inputs individually**, even with zero assumption on $|\kappa_V| \le 1$ and arbitrary $\mathcal{B}_{\mathrm{undet}} \ge 0$.
- Under $|\kappa_V| \le 1$ (valid in all singlet Higgs-portal DM models where $\kappa_V = \cos\theta \le 1$), the joint posterior moves from `0` (Gfitter alone, `0.0638`) up to `+0.0310` due to the direct Run 1+2 fluctuation, yielding `0.0692` (`-34.7%` below direct `0.1060`) and collapsing the excess significance to **`1.37σ` ($p_0 = 0.0909$)**.
- Adding a shared multiplicative nuisance $f_{\mathrm{th}} = 4.0\%$ (covering shared Higgs cross-section/lumi theory **and** Gfitter's $\kappa_V^2 = 1.018^{+0.024}_{-0.020}$ variation in the direct searches) shifts `Bayes95` by only **`+0.0004`** (`0.0692 -> 0.0696`, $|\kappa_V|\le 1$) and **`+0.0006`** (`0.0802 -> 0.0808`, `resolved`), leaving $Z_0$ strictly invariant.
- Setting $\mathcal{B}_{\mathrm{undet}} = 0$ (minimal portal) gives identical `Bayes95` for `general`, `resolved`, and `|\kappa_V|\le 1` (`0.0968`, `0.0802`, `0.0692`), with only tiny `Z_0` shifts (`1.738` vs `1.729` for `resolved`).
- Secondary cross-check with superseded ATLAS `2207.00092` global HEPData `Aux Fig. 24j` (`0.0479 ± 0.0410`, `CL_s` 95% = `0.1174`) + CMS `2303.01214v2`: $\hat{\mathcal{B}} = +0.0635^{+0.0297}_{-0.0292}$, `CL_s` 95% = `0.1126`, $Z_0 = 2.142\sigma$.

**Answer to PC-1496 on current data:** There is **no** established excess above $\mathcal{B}_{4\nu}^{\mathrm{SM}} = 0.11067\%$. Including non-overlapping 2026 EWPO+visible-Higgs constraints moves the bound down to **`8.0%`** (general resolved, no $|\kappa_V|\le 1$) or **`6.9%`** ($|\kappa_V|\le 1$), still **`63`–`73×`** above SM $4\nu$, and lowers the mild direct fluctuation from `2.00σ` (`2.09σ` rounded Gaussian) to `1.73σ` / `1.37σ`.

### 2.5 Sensitivity Gap and Future Colliders (`A16`)

Using unrounded direct $\sigma_0 = 0.02896$ (`exp = 0.05676`), statistics-only scaling $\sigma(\mathcal{L}) \propto \mathcal{L}^{-1/2}$ requires:
- $95\%$ CL sensitivity to $\mathcal{B}_{4\nu}^{\mathrm{SM}} = 0.11067\%$: $\sigma_{\mathrm{req}} = 5.65\times 10^{-4}$ (**`2,630×`** current luminosity),
- $3\sigma$ evidence: $\sigma_{\mathrm{req}} = 3.69\times 10^{-4}$ (**`6,163×`**),
- $5\sigma$ discovery: $\sigma_{\mathrm{req}} = 2.21\times 10^{-4}$ (**`17,119×`**).

ATLAS `2301.10731v2` Sec. 4 states removing all systematics would improve its limit by $50\%$, implying a systematic floor of $\mathcal{B}_{95}^{\mathrm{sys}} = 0.077\times\sqrt{3}/2 = \mathbf{6.67\%}$ (**`60.3×`** SM $4\nu$). Snowmass 2021 (`2209.13128v2` Fig. 29, p. 79) and PDG 2026 `[194]` 95% CL projections vs. $\mathcal{B}_{4\nu}^{\mathrm{SM}} = 0.11067\%$: HL-LHC `2.6%` (`23.5×` SM, `0.08σ`; PDG `[194]` `1.9%`, `17.2×`), HL-LHC+LHeC `2.3%` (`20.8×`), CEPC/FCC-ee$_{240}$/ILC$_{250}$ `0.3%` (`2.71×`, `0.72σ`), and **FCC-ee/eh/hh `0.025%` (`0.226×` SM, `8.68σ`)**.

---

## Theorem 3 — Higgs-Portal Dark-Matter Conversion & Thermal Relic Funnel

SymPy certifies exact coupling-independent ratios $\sigma_{\mathrm{SI}}^{\chi N} / \Gamma(H\to\chi\chi)$ for all four canonical EFT portals ($\mu_{\chi N} = m_\chi m_N / (m_\chi + m_N)$, $\beta_\chi = \sqrt{1 - 4 m_\chi^2/m_H^2}$, $f_N = 0.308$, $m_N = 0.938919\,\mathrm{GeV}$):

1. **Real scalar:** $\sigma_{\mathrm{SI}}/\Gamma = \frac{8 f_N^2 m_N^2 \mu^2}{v^2 m_H^3 m_S^2 \beta}$.
2. **Majorana fermion:** $\sigma_{\mathrm{SI}}/\Gamma = \frac{16 f_N^2 m_N^2 \mu^2}{v^2 m_H^5 \beta^3}$.
3. **Dirac fermion:** exact **`1/2`** of Majorana ($\Gamma_D = 2\Gamma_M$ at equal $\sigma_{\mathrm{SI}}$).
4. **Real vector:** $\sigma_{\mathrm{SI}}/\Gamma = \frac{32 f_N^2 m_N^2 \mu^2 m_V^2}{v^2 m_H^7 (1 - 4 m_V^2/m_H^2 + 12 m_V^4/m_H^4)\beta}$ (EFT requires UV completion via a dark Higgs).
5. **Pseudoscalar Majorana:** $\beta^1$ vs $\beta^3$ enhances $\Gamma$ by **`2.768×`** ($50\,\mathrm{GeV}$) and **`12.451×`** ($60\,\mathrm{GeV}$).

90% CL benchmark comparison across bounds:
- **ATLAS `2301.10731v2` ($\mathcal{B}_{90} < 0.093$, `A4`):** scalar (`50 GeV`) **`5.22e-46 cm^2`** (quoted `~1e-45`), Majorana (`1 GeV`) **`2.77e-47 cm^2`** (`~2e-47`), vector (`0.1 GeV`) **`1.23e-54 cm^2`** (`~1e-54`).
- **Direct A+C NLL ($\mathcal{B}_{90} < 0.09542$):** scalar (`50 GeV`) **`5.37e-46 cm^2`**.
- **Joint A+C + Gfitter `resolved` ($\mathcal{B}_{90} < 0.0718$):** scalar (`50 GeV`) **`3.94e-46 cm^2`** (**`-24.6%`** vs ATLAS).
- **Joint A+C + Gfitter $|\kappa_V|\le 1$ ($\mathcal{B}_{90} < 0.0610$):** scalar (`50 GeV`) **`3.31e-46 cm^2`** (**`-36.6%`** vs ATLAS).

**C++17 Gondolo–Gelmini thermal relic funnel (`sv_rel_res < 8e-12`):** $\mathcal{B}_{\mathrm{inv}}^{\mathrm{relic}} = 99.5\%$ (`10 GeV`), $98.0\%$ (`40 GeV`), $31.7\%$ (`50 GeV`, excluded), $0.341\%$ (`55 GeV`, blind gap), $0.0325\%$ (`58 GeV`, below SM $4\nu$), $0.00779\%$ (`60 GeV`), $0.00206\%$ (`62 GeV`).

---

## Theorem 4 — Dynamic Primary-Source Audit (`18` Checked, `2` Genuine Source Discrepancies, `4` Notes, `6` Manual)

Every numeric field, `category`, and `discrepancy_flagged` boolean is computed dynamically in `scripts/compute_all.py` and **independently recomputed and asserted** in `verify.py`. Only genuine source/citation errors (`source_discrepancy`) increment `discrepancies_flagged`.

| ID | Category | Flag | Source & Finding |
| --- | --- | --- | --- |
| `A1` | `consistency_check` | No | `2301.10731v2` Table 1: 5 Run 2 subchannels IVW `+0.0359 ± 0.0397`, $\chi^2/\mathrm{dof} = 0.74/4$ vs `+0.04 ± 0.04`. |
| `A2` | `consistency_check` | No | `2301.10731v2` Table 1: Run 1+2 IVW `+0.0352 ± 0.0384`; Brazil band matches $q_\mu$ (`0.13%`/`0.86%`). |
| `A3` | `consistency_check` | No | `2301.10731v2` Sec. 5: Gaussian 90% CL `0.0940` vs `0.093` (exact NLL gives `0.09278`). |
| `A4` | `consistency_check` | No | `2301.10731v2` Sec. 5: reproduces `~1e-45` (S), `2e-47` (M), `1e-54` (V) $\mathrm{cm}^2$. |
| `A5` | `consistency_check` | No | `2303.01214v2` Table 9: 4 CMS tags IVW `+0.0797 ± 0.0406`, $\chi^2/\mathrm{dof} = 2.42/3$ vs `+0.08 ± 0.04`. |
| `A6` | `consistency_check` | No | `2303.01214v2` + HEPData `ins2637936`: unrounded `0.154 / 0.084` infers `+0.08295` ($\sigma_{\mathrm{eff}} = 0.04286$, matching NLL width `0.0432`). |
| `A7` | `non_gaussian_band` | No | `2201.11585v2` Sec. 0.7: $\pm 2\sigma$ Brazil band deviates `7.3%` from Gaussian $q_\mu$ (finite-sample/rounding behavior, **not** a source error). |
| `A8` | `convention_difference` | No | `2608.07332v1` ($125.09$) vs `2602.18611v2` ($125.38\,\mathrm{GeV}$): expected **`+2.658%`** YR4 $m_H$ threshold shift (**not** a source error). |
| `A9` | `cross_channel_check` | No | Pure-LH $H\to 4\nu$ (`+19.90%`/id. ch.) vs YR4 $H\to 4e$ (`+10.31%`): $Z\to e^+e^-$ chiral weight **`0.5112`** predicts **`+10.17%`** (residual **`-0.13` pp**; **agrees**, **not** a source error). |
| `A10` | `consistency_check` | No | `2602.18611v2` Table 0.9.2: Gaussian 95% CL `0.1366`/`0.1179` consistent with `< 13%`. |
| `A11` | `ew_radiative_correction` | No | PDG 2026 `S044` vs tree $G_F$: expected universal EW $\rho_Z = +0.2908\%$ (`+0.5825%` $\rho_Z^2$ on $4\nu$; **not** a source error). |
| `A12` | `consistency_check` | No | `2607.09861v1` Secs. 3.4–3.5: $\Gamma_{H,\mathrm{tot}}$ implies `0.240`/`0.144` vs reported `0.27`/`0.17`. |
| `A13` | `consistency_check` | No | Rounded gains `22%`, `4%`, `20%` match `22.33%`, `3.75%`, `20.00%`; unrounded CMS HEPData (`0.101→0.084`) gives `16.83%`. |
| **`A14`** | **`source_discrepancy`** | **Yes** | **`rpp2026-rev-higgs-boson.pdf` Sec. 11.4.3.1 (p. 68):** labels ATLAS `<10.7% (7.7% exp)` and CMS `<15% (8% exp)` as "Run 2 results"; both include Run 1 (Run 2 alone: `11.3%/8.0%`, `16%/9%`, HEPData `15.7%/9.0%`). |
| **`A15`** | **`source_discrepancy`** | **Yes** | **`rpp2026-rev-higgs-boson.pdf` Eq. (11.21) (p. 35):** quotes CMS `[239]=2602.18611` as 95% CL `<12%, <11%`, whereas both `v1` and `v2` print `<13%, <21%` ($|\kappa_V|\le 1$) and `<13%, <25%` (off-shell) (`0.00+0.11` is 68% CL edge); also cites superseded ATLAS `[255]=2207.00092`. |
| `A16` | `consistency_check` | No | `2209.13128v2` Fig. 29 (p. 79): only FCC-hh (`0.025%`) probes below SM $4\nu$ (`0.226×`, `8.68σ`); CEPC/FCC-ee$_{240}$/ILC$_{250}$ sits at `2.71×`. |
| `A17` | `consistency_check` | No | Vector-PDF NLL validation: ATLAS `0.10657`/`0.09278` (diff `0.00043`/`0.00022`) and CMS `0.15336` vs HEPData `0.154` (diff `0.00064`). |
| `A18` | `consistency_check` | No | Gfitter `2607.09861v1` Fig. 10 validation: `0.2738, 0.1654, 0.0844, 0.0638` vs `0.27, 0.17, 0.09, 0.07` (max `|diff| = 0.0062`). |

Manual-reading-only items `M1`–`M6` are cataloged in `sources.md` and `data/certificates.json`.

---

## Honest Limitations

1. **No new collider data or RooFit workspaces:** Profile likelihoods are extracted from published ROOT vector PDFs (`CC BY 4.0`) and HEPData tables; full joint experimental nuisance-parameter correlation matrices (e.g. correlated `V+jets` theory modelling between ATLAS and CMS) are not published.
2. **Gfitter `2607.09861v1` assumptions:** The EWPO+visible-Higgs combination uses the leading-logarithmic oblique $(S, T)$ approximation ($\widetilde{\Lambda} = 3\,\mathrm{TeV}$, cross-checked at `1 TeV`), symmetrized visible Higgs signal-strength errors, and neglects ATLAS–CMS correlations in the visible rates. The `|\kappa_V|\le 1` curve assumes no custodial-violating triplet enhancement of $HVV$ (valid for singlet Higgs-portal mixing $\kappa_V = \cos\theta \le 1$). Direct `H->inv` assumes $\kappa_i = 1$, accounted for via the multiplicative $f_{\mathrm{th}} = 4\%$ check ($\Delta\mathcal{B}_{95} \le +0.0006$).
3. **Tree-level CM + residual EW:** `H -> 4nu` omits full NLO EW corrections (`Prophecy4f`, $\sim 2\%$), and the Gondolo–Gelmini relic scan is a leading-order anchored benchmark.
4. **No observation claim:** Even combining direct and indirect bounds leaves $\mathcal{B}_{95}/\mathcal{B}_{4\nu}^{\mathrm{SM}} \approx 63$–$96\times$ and $Z_0 = 1.37$–$2.00\sigma$; PC-1496 remains open.
