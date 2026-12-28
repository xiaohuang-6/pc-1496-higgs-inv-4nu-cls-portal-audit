# Proof and Certified Numerical Results — PC-1496

**Problem:** [PC-1496](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1496) — *An excess of invisible decays of the 125 GeV Higgs boson* (*"Is the fraction of invisible Higgs decays larger than the neutrino prediction?"*).

**Status:** Strictly a **partial result**. Neither direct nor global LHC measurements currently detect a statistically significant excess above the Standard Model prediction $\mathcal{B}(H \to ZZ^* \to 4\nu) \approx 0.11\%$, nor can current data exclude BSM invisible contributions below $\sim 10\%$.

---

## Theorem 1 — First-Principles SM $H \to ZZ^* \to 4\nu$ Partial Width, Pauli Interference, and Scheme Equivalence

### 1.1 Exact Matrix Element and Identical-Flavor Pauli Interference

From the Standard Model electroweak Lagrangian in the $G_\mu$ input scheme ($v = (\sqrt{2} G_F)^{-1/2} = 246.2196\,\mathrm{GeV}$), the tree-level vertices are $H Z^\mu Z^\nu \to i(2 m_Z^2 / v) g^{\mu\nu}$ and $Z^\mu \bar{\nu}_\ell \nu_\ell \to -i(m_Z/v)\gamma^\mu P_L$, where $P_L = \frac{1}{2}(1 - \gamma_5)$. Because the outgoing neutrinos are treated as massless, the longitudinal $q_\mu q_\nu / m_Z^2$ terms in the unitary-gauge $Z$ propagator vanish identically upon contraction with $\bar{u}_L(p_i)\gamma^\mu v_L(p_j)$, rendering the tree amplitude strictly gauge-invariant.

For $H(P) \to \nu(p_1)\bar{\nu}(p_2)\nu(p_3)\bar{\nu}(p_4)$ with propagator denominator $D(s)$ and $c = 2 m_Z^4 / v^3$:

- **Direct amplitude** $\mathcal{M}_1$ pairs $(1,2)$ and $(3,4)$. By the chiral Fierz identity $\langle 1|\gamma_\mu|2]\langle 3|\gamma^\mu|4] = 2\langle 13\rangle[42]$, its spin-summed square is:
  $$|\mathcal{M}_1|^2 = \frac{4 c^2\, s_{13} s_{24}}{|D(s_{12})|^2 |D(s_{34})|^2}, \qquad s_{ij} = 2 p_i\cdot p_j.$$
- **Crossed amplitude** $\mathcal{M}_2$ (for identical flavor $\nu_i\bar{\nu}_i\nu_i\bar{\nu}_i$) swaps $p_1 \leftrightarrow p_3$ with an overall Fermi-statistics minus sign. Because $\langle 31\rangle = -\langle 13\rangle$, the two minus signs cancel identically, so $\mathcal{M}_1$ and $\mathcal{M}_2$ share the **exact same spinor factor** $\langle 13\rangle[42]$:
  $$2\,\mathrm{Re}(\mathcal{M}_1 \mathcal{M}_2^*) = +\frac{8 c^2\, s_{13} s_{24}}{1}\,\mathrm{Re}\!\left(\frac{1}{D(s_{12}) D(s_{34}) D(s_{14})^* D(s_{32})^*}\right).$$

**Symbolic certification (`scripts/compute_all.py` and independently in `verify.py`):** Explicit $4\times 4$ Weyl-basis Dirac traces evaluated on three independent exact rational massless 4-momentum configurations (two in `compute_all.py`, one fresh set in `verify.py`) verify identically:
- $\mathrm{Tr}[\not{p}_1\gamma_\mu P_L\not{p}_2\gamma_\nu P_L]\mathrm{Tr}[\not{p}_3\gamma^\mu P_L\not{p}_4\gamma^\nu P_L] = 4 s_{13} s_{24}$,
- $-\mathrm{Tr}[\not{p}_1\gamma_\mu P_L\not{p}_2\gamma_\nu P_L\not{p}_3\gamma^\mu P_L\not{p}_4\gamma^\nu P_L] = +4 s_{13} s_{24}$ (ratio $= +1$, strictly constructive interference).

### 1.2 Exact 2D Double-Off-Shell Formula and Keung–Marciano NWA

There are $3$ unordered distinct-flavor final states ($\nu_e\bar{\nu}_e\nu_\mu\bar{\nu}_\mu$, $\nu_e\bar{\nu}_e\nu_\tau\bar{\nu}_\tau$, $\nu_\mu\bar{\nu}_\mu\nu_\tau\bar{\nu}_\tau$, symmetry factor $1$) and $3$ identical-flavor final states ($\nu_i\bar{\nu}_i\nu_i\bar{\nu}_i$, symmetry factor $1/(2!2!) = 1/4$). Summing the non-interference parts yields weight $3(1) + 3\cdot\frac{1}{4}(1+1) = \frac{9}{2}$, while the interference term carries weight $3\cdot\frac{1}{4}\cdot 2 = \frac{3}{2}$ (so identical-flavor channels contribute $\frac{1}{3}$ of the non-interference rate).

Averaging $4 s_{13} s_{24}$ over the two $Z^*$ decay angles yields $\frac{4}{9}(2 s_1 s_2 + (m_H^2 - s_1 - s_2)^2/4) = \frac{1}{9}(\lambda(m_H^2, s_1, s_2) + 12 s_1 s_2)$ (SymPy residual $= 0$). Combining with the exact 4-body phase space $d\Phi_4 = (2^{11}\pi^5 m_H^2)^{-1}\sqrt{\lambda}\,ds_1 ds_2\,\frac{dc_1}{2}\frac{dc_2}{2}\frac{d\phi}{2\pi}$ and flux factor $(2 m_H)^{-1}$ gives:
$$\Gamma_{4\nu}^{\mathrm{no\text{-}int}} = \frac{m_Z^8}{2048\pi^5 m_H^3 v^6}\int_{\sqrt{s_1}+\sqrt{s_2}<m_H} ds_1 ds_2\,\frac{\sqrt{\lambda(m_H^2,s_1,s_2)}\,[\lambda(m_H^2,s_1,s_2)+12 s_1 s_2]}{|D(s_1)|^2 |D(s_2)|^2}.$$

In the narrow-width approximation (NWA, one on-shell $Z$ and one off-shell $Z^*$, $\Gamma_Z \to 0$ in the $Z^*$ propagator), this collapses to the Keung–Marciano formula:
$$\Gamma_{4\nu}^{\mathrm{NWA}} = \frac{G_F^2 m_Z^4 m_H}{64\pi^3}\,R(\epsilon)\,\mathrm{BR}_{\mathrm{tree}}(Z\to\mathrm{inv}), \qquad \epsilon = \frac{m_Z}{m_H},$$
where $R(\epsilon) = \frac{3(1-8\epsilon^2+20\epsilon^4)}{\sqrt{4\epsilon^2-1}}\arccos\!\frac{3\epsilon^2-1}{2\epsilon^3} - \frac{1-\epsilon^2}{2\epsilon^2}(2-13\epsilon^2+47\epsilon^4) - \frac{3}{2}(1-6\epsilon^2+4\epsilon^4)\ln\epsilon^2$. We also verify symbolically in SymPy that the sum over all SM light fermions satisfies $\sum_f N_c (v_f^2 + a_f^2) = 18\,\delta_Z'$ with $\delta_Z' = \frac{7}{12}-\frac{10}{9}s_W^2+\frac{40}{27}s_W^4$, and the $3\nu$ sum equals $\frac{3}{2}$ (fraction $\frac{1}{12}$, so $3/192 = 1/64$).

### 1.3 Tree-Level Running-Width $\equiv$ Complex-Mass-Scheme Identity

With experimental lineshape parameters $(M_Z, \Gamma_Z)$ and $\gamma_Z = \Gamma_Z / M_Z$, the running-width propagator satisfies $s - M_Z^2 + i s\gamma_Z = (1 + i\gamma_Z)(s - \mu_Z^2)$, where $\mu_Z^2 = m_{Z,p}^2 - i m_{Z,p}\Gamma_{Z,p}$ with $m_{Z,p} = M_Z/\sqrt{1+\gamma_Z^2}$ and $\Gamma_{Z,p} = \Gamma_Z/\sqrt{1+\gamma_Z^2}$. In the $G_\mu$ scheme, replacing $m_Z \to \mu_Z$ in both the $HZZ$ and $Z\nu\nu$ vertices scales the numerator by $|\mu_Z^2|^4 = M_Z^8 / (1+\gamma_Z^2)^2$, which matches the factor $(1+\gamma_Z^2)^{-2} = 0.99850382275689$ from the two running-width denominators identically. Thus:
$$\Gamma_{4\nu}^{\mathrm{no\text{-}int}}(\mathrm{RW}) \equiv \Gamma_{4\nu}^{\mathrm{no\text{-}int}}(\mathrm{CMS}).$$
Relative to fixed-width $\mathrm{FW}(M_Z)$, the $-34\,\mathrm{MeV}$ pole-mass shift boosts the threshold rate by $\approx +0.623\%$, combining with $-0.150\%$ from $(1+\gamma_Z^2)^{-2}$ for a net $+0.473\%$ shift.

### 1.4 Certified Numerical Results ($m_H = 125.13\,\mathrm{GeV}$, $m_Z = 91.1879\,\mathrm{GeV}$, $\Gamma_Z = 2.4955\,\mathrm{GeV}$, $\Gamma_H^{\mathrm{SM}} = 4.1052\,\mathrm{MeV}$)

Inputs are from PDG 2026 Live (`S126`, `S044`) and LHCHXSWG YR4 (`CERNYellowReportPageBR`, interpolated between $125.10$ and $125.20\,\mathrm{GeV}$).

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
- **EW $\rho_Z$ factor (`A11`):** Tree-level $\mathrm{BR}(Z\to\mathrm{inv}) = 0.199420$ vs PDG 2026 $0.20000 \pm 0.00055$ gives $\rho_Z = 1.002908$ (`+0.291%`), implying $\rho_Z^2 = 1.005825$ (`+0.583%`) on $H\to 4\nu$.
- **Full NLO EW residual (`hep-ph/0604011`):** In the $G_\mu$ scheme, residual $\mathcal{O}(\alpha)$ EW corrections to $H\to ZZ^*\to 4f$ partial widths are $+2.1\%$ to $+2.3\%$ at $M_H = 140\,\mathrm{GeV}$ (comparable in magnitude and partially offsetting scheme choices; this work does not run `Prophecy4f` at $125.13\,\mathrm{GeV}$).
- **Neutrino-mass correction:** For $\sum m_\nu < 0.12\,\mathrm{eV}$, $\mathcal{O}(m_\nu^2/m_Z^2) \le 1.73\times 10^{-24}$ (completely negligible).
- **Cross-check vs. LHCHXSWG YR4 `H -> 4e` (`A9`):** Weighting our pure-LH identical-flavor $4\nu$ boost (`+19.90%`) by the $Z\to e^+e^-$ chiral interference fraction $(g_L^4 + g_R^4)/(g_L^2 + g_R^2)^2 = 0.5112$ (at $s_W^2 = 0.2312$) predicts $+10.17\%$ for $H\to 4e$, matching official YR4 $\mathrm{BR}(4e)/[\frac{1}{2}\mathrm{BR}(2e2\mu)] - 1 = 3.280\times 10^{-5} / (0.5\times 5.947\times 10^{-5}) - 1 = +10.31\%$ to `0.14` percentage points.

---

## Theorem 2 — Exact CCGV $\mathrm{CL}_s$ Inversion, ATLAS+CMS Combination, Excess Test & Sensitivity Gap

### 2.1 Asymptotic $\mathrm{CL}_s$ Inversion (`arXiv:1007.1727`)

In the Gaussian asymptotic limit, the median expected one-sided $\mathrm{CL}_s = \alpha$ upper limit satisfies $\mathcal{B}_{95}^{\mathrm{exp}} = \sigma\,\Phi^{-1}(1 - \alpha/2)$, giving $z_{95}^{\mathrm{med}} = 1.959964$ (distinct from $\mathrm{CL}_{s+b} = 0.05$ at $1.644854$). For the $\pm N\sigma$ Brazil band, unbounded $q_\mu$ predicts $\mathcal{B}_{95}^{(N)} = \sigma[N + \Phi^{-1}(1 - \alpha\Phi(N))]$, while bounded $\tilde{q}_\mu$ ($\hat{\mu}\ge 0$) departs for $N < 0$.

- **ATLAS `arXiv:2301.10731v2` Table 1 (Run 1+2):** $\mathcal{B}_{95}^{\mathrm{exp}} = 0.077^{+0.030}_{-0.022}$ implies $\sigma_{\mathrm{eff}} = 0.03929$. Unbounded $q_\mu$ reproduces the $+1\sigma$ (`0.107`) and $-1\sigma$ (`0.055`) bands to **`0.13%`** and **`0.86%`** (vs `7.75%` error at $-1\sigma$ under $\tilde{q}_\mu$). Inverting $\mathcal{B}_{95}^{\mathrm{obs}} = 0.107$ gives $\hat{\mathcal{B}} = +0.0391$ (reported: **`+0.04 ± 0.04`**); predicted 90% CL is `0.0940` (reported: **`0.093`**).
- **CMS `arXiv:2303.01214v2` Table 0.9 (Run 1+2):** $\mathcal{B}_{95}^{\mathrm{exp}} = 0.08$ implies $\sigma_{\mathrm{eff}} = 0.04082$; inverting $\mathcal{B}_{95}^{\mathrm{obs}} = 0.15$ gives $\hat{\mathcal{B}} = +0.0824$ (reported: **`+0.08 ± 0.04`**, $Z_0 = 2.02\sigma$).
- **CMS VBF `arXiv:2201.11585v2` (2012–2018):** `0.10 [0.07, 0.14] [0.05, 0.20]` shows mild $\pm 2\sigma$ non-Gaussianity (`+7.3%` at $-2\sigma$, `-6.7%` at $+2\sigma$ vs $q_\mu$; `+30.6%` at $-2\sigma$ vs $\tilde{q}_\mu$), flagged in `A7`.

### 2.2 Non-Overlapping Direct Run 1+2 ATLAS + CMS GLS Combination

Combining ATLAS (`0.04`, $\sigma_1 = 0.03929$) and CMS (`0.08`, $\sigma_2 = 0.04082$) via $2\times 2$ BLUE/GLS across inter-experiment correlation $\rho \in [0, 0.5]$ (no overlapping events):

| $\rho$ | $w_{\mathrm{ATLAS}}$ | $\hat{\mathcal{B}}_{\mathrm{comb}}$ | $\sigma_{\mathrm{comb}}$ | $\mathcal{B}_{95}^{\mathrm{obs}}$ | $\mathcal{B}_{95}^{\mathrm{exp}}$ | $Z_{\mathrm{vs}\,0}$ | $Z_{\mathrm{vs}\,4\nu}$ | $p_0$ vs SM | Tension ($\sigma$) | $\mathcal{B}_{95}^{\mathrm{obs}}/\mathcal{B}_{4\nu}^{\mathrm{SM}}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `0.0` | `0.5191` | `0.05924` | `0.02831` | `0.10605` | `0.05548` | `+2.093` | `+2.054` | `0.02000` | `0.706` | `95.8×` |
| `0.1` | `0.5212` | `0.05915` | `0.02969` | `0.10832` | `0.05818` | `+1.993` | `+1.955` | `0.02527` | `0.744` | `97.9×` |
| `0.2` | `0.5239` | `0.05905` | `0.03100` | `0.11047` | `0.06077` | `+1.904` | `+1.869` | `0.03083` | `0.789` | `99.8×` |
| `0.3` | `0.5273` | `0.05891` | `0.03227` | `0.11252` | `0.06324` | `+1.826` | `+1.791` | `0.03662` | `0.844` | `101.7×` |
| `0.4` | `0.5318` | `0.05873` | `0.03348` | `0.11446` | `0.06563` | `+1.754` | `+1.721` | `0.04264` | `0.911` | `103.4×` |
| `0.5` | `0.5382` | `0.05847` | `0.03465` | `0.11626` | `0.06792` | `+1.687` | `+1.655` | `0.04892` | `0.998` | `105.1×` |

(Cross-check using printed rounded $\sigma = 0.04, 0.04$ at $\rho=0$: $\hat{\mathcal{B}} = 0.06000 \pm 0.02828$, $Z_{\mathrm{vs}\,0} = 2.121\sigma$, $Z_{\mathrm{vs}\,4\nu} = 2.082\sigma$.)

**Physical interpretation:** This is a **mild, statistically non-significant excess ($1.66$–$2.05\sigma$, $p_0 = 0.020$–$0.049$)** — well below $3\sigma$ evidence and $5\sigma$ discovery. Furthermore, including visible Higgs decay rates pulls the central value slightly lower: CMS 2026 (`arXiv:2602.18611v2` Table 0.9.2) gives $\mathcal{B}_{\mathrm{inv}} = 0.05 \pm 0.04$ (`< 13%`, off-shell) and $0.07^{+0.04}_{-0.06}$ (`< 13%`, $|\kappa_V|\le 1$); ATLAS 2026 (`arXiv:2608.07332v1` Table 8) gives $B_{\mathrm{inv}} < 12\%$ (`7.6%`/`7.5%` exp); and Gfitter 2026 (`arXiv:2607.09861v1` Sec. 3.5, **no direct $H\to\mathrm{inv}$ input**) gives $\mathcal{B}_{i+u} < 0.17$ (general) and $< 0.09$ (resolved). **Answer to PC-1496 on current data:** There is **no** established excess above the SM neutrino prediction; $\mathcal{B}_{\mathrm{inv}}$ remains bounded near $\sim 10$–$13\%$, roughly $96$–$105\times$ above $\mathcal{B}_{4\nu}^{\mathrm{SM}}$.

### 2.3 Sensitivity Gap and Future Colliders (`A16`)

Using $\sigma_0 = 0.02831$ ($\rho = 0$), statistics-only scaling $\sigma(\mathcal{L}) \propto \mathcal{L}^{-1/2}$ requires:
- $95\%$ CL sensitivity to $\mathcal{B}_{4\nu}^{\mathrm{SM}} = 0.11067\%$: $\sigma_{\mathrm{req}} = 5.65\times 10^{-4}$ (**`2,514×`** current luminosity),
- $3\sigma$ evidence: $\sigma_{\mathrm{req}} = 3.69\times 10^{-4}$ (**`5,889×`**),
- $5\sigma$ discovery: $\sigma_{\mathrm{req}} = 2.21\times 10^{-4}$ (**`16,359×`**).

Moreover, ATLAS `2301.10731v2` Sec. 4 notes that removing all systematics would improve its limit by $50\%$, implying a current systematic floor of $\mathcal{B}_{95}^{\mathrm{sys}} = 0.077\times\sqrt{3}/2 = \mathbf{6.67\%}$ (**`60.3×`** above SM $4\nu$). Comparing Snowmass 2021 (`2209.13128v2` Fig. 29, p. 79) and PDG 2026 Eq. (11.21) (`[194]`) 95% CL projections against $\mathcal{B}_{4\nu}^{\mathrm{SM}} = 0.11067\%$:
- HL-LHC: `2.6%` (`23.5×` SM, `0.08σ`); PDG `[194]` `1.9%` (`17.2×` SM, `0.11σ`),
- HL-LHC + LHeC: `2.3%` (`20.8×` SM, `0.09σ`),
- CEPC / FCC-ee$_{240}$ / ILC$_{250}$: `0.3%` (`2.71×` SM, `0.72σ`),
- **FCC-ee/eh/hh**: `0.025%` (**`0.226×` SM, `8.68σ` sensitivity**).

---

## Theorem 3 — Higgs-Portal Dark-Matter Conversion & Thermal Relic Funnel

SymPy certifies exact coupling-independent ratios $\sigma_{\mathrm{SI}}^{\chi N} / \Gamma(H\to\chi\chi)$ for all four canonical EFT portals (with $\mu_{\chi N} = m_\chi m_N / (m_\chi + m_N)$, $\beta_\chi = \sqrt{1 - 4 m_\chi^2/m_H^2}$, $f_N = 0.308$ from `2301.10731v2` Sec. 5 fn. 2, $m_N = 0.938919\,\mathrm{GeV}$):

1. **Real scalar** ($\mathcal{L} \supset -\frac{1}{2}\lambda_{HSS} H^\dagger H S^2$): $\sigma_{\mathrm{SI}}/\Gamma = \frac{8 f_N^2 m_N^2 \mu^2}{v^2 m_H^3 m_S^2 \beta}$.
2. **Majorana fermion** ($\mathcal{L} \supset -\frac{\lambda_{H\chi\chi}}{2\Lambda} H^\dagger H\bar{\chi}\chi$): $\sigma_{\mathrm{SI}}/\Gamma = \frac{16 f_N^2 m_N^2 \mu^2}{v^2 m_H^5 \beta^3}$.
3. **Dirac fermion** ($\mathcal{L} \supset -\frac{\lambda_{H\psi\psi}}{\Lambda} H^\dagger H\bar{\psi}\psi$): exact **`1/2`** of Majorana ($\Gamma_D = 2\Gamma_M$ at equal $\sigma_{\mathrm{SI}}$).
4. **Real vector** ($\mathcal{L} \supset +\frac{1}{2}\lambda_{HVV} H^\dagger H V_\mu V^\mu$): $\sigma_{\mathrm{SI}}/\Gamma = \frac{32 f_N^2 m_N^2 \mu^2 m_V^2}{v^2 m_H^7 (1 - 4 m_V^2/m_H^2 + 12 m_V^4/m_H^4)\beta}$ (longitudinal Goldstone enhancement; note EFT unitarity limits require UV completion via a dark Higgs).
5. **Pseudoscalar Majorana** ($\bar{\chi}i\gamma_5\chi$): $\beta^1$ vs $\beta^3$ enhances $\Gamma$ by **`2.768×`** ($50\,\mathrm{GeV}$) and **`12.451×`** ($60\,\mathrm{GeV}$) while $q^2$-suppressing SI direct detection.

At ATLAS 90% CL ($\mathcal{B}_{\mathrm{inv}} < 0.093$), our formula reproduces Sec. 5 directly (`A4`):
- Scalar ($50\,\mathrm{GeV}$): **`5.22e-46 cm^2`** (quoted: $\sim 10^{-45}$),
- Majorana ($1\,\mathrm{GeV}$): **`2.77e-47 cm^2`** (quoted: $\sim 2\times 10^{-47}$),
- Vector ($1\,\mathrm{GeV}$ / $0.1\,\mathrm{GeV}$): **`3.53e-51` / `1.23e-54 cm^2`** (quoted: $\sim 10^{-54}$).

**C++17 Gondolo–Gelmini thermal relic funnel (`sv_rel_res < 8e-12`, target $\langle\sigma v\rangle = 2.2\times 10^{-26}\,\mathrm{cm}^3/\mathrm{s}$):** Representative points (`data/cpp_results.json`) give $\mathcal{B}_{\mathrm{inv}}^{\mathrm{relic}} = 99.5\%$ ($10\,\mathrm{GeV}$), $98.0\%$ ($40\,\mathrm{GeV}$), $31.7\%$ ($50\,\mathrm{GeV}$, ruled out), $0.341\%$ ($55\,\mathrm{GeV}$, inside the blind gap above SM $4\nu$), $0.0325\%$ ($58\,\mathrm{GeV}$, **below** SM $4\nu$), $0.00779\%$ ($60\,\mathrm{GeV}$), and $0.00206\%$ ($62\,\mathrm{GeV}$).

---

## Theorem 4 — Dynamic Primary-Source Audit (`16` Checked, `6` Flagged, `6` Manual)

Zero hardcoded booleans; every flag is recomputed dynamically inside `scripts/compute_all.py` and verified inside `verify.py`.

| ID | Source | Flag | Key Finding |
| --- | --- | --- | --- |
| `A1` | `2301.10731v2` Table 1 | No | 5 Run 2 subchannels give IVW `+0.0359 ± 0.0397`, $\chi^2/\mathrm{dof} = 0.74/4$ vs printed `+0.04 ± 0.04`. |
| `A2` | `2301.10731v2` Table 1 | No | Run 1+2 IVW `+0.0352 ± 0.0384`; inferred $\hat{\mathcal{B}} = +0.0391$; Brazil band matches $q_\mu$ (`0.13%`/`0.86%`). |
| `A3` | `2301.10731v2` Sec. 5 | No | 90% CL pred `0.0940` vs printed `0.093` (`Δ = 0.0010`). |
| `A4` | `2301.10731v2` Sec. 5 | No | Reproduces `~1e-45` (S), `2e-47` (M), `1e-54` (V) $\mathrm{cm}^2$ at `f_N=0.308`, `BR<0.093`. |
| `A5` | `2303.01214v2` Table 0.9 | No | 4 CMS tags give IVW `+0.0797 ± 0.0406`, $\chi^2/\mathrm{dof} = 2.42/3$ vs printed `+0.08 ± 0.04`. |
| `A6` | `2303.01214v2` Sec. 0.9 | No | Obs `0.15` / exp `0.08` infers $\hat{\mathcal{B}} = +0.0824$ ($Z_0 = 2.02\sigma$). |
| `A7` | `2201.11585v2` Sec. 0.7 | **Yes** | CMS VBF `±2σ` band deviates `+7.3%`/`-6.7%` from Gaussian $q_\mu$ (`+30.6%` from $\tilde{q}_\mu$). |
| `A8` | `2608.07332v1` vs `2602.18611v2` | **Yes** | $m_H = 125.09$ (ATLAS) vs $125.38\,\mathrm{GeV}$ (CMS) shifts SM $H\to 4\nu$ by **`+2.66%`** (YR4) / **`+3.11%`** (tree KM). |
| `A9` | LHCHXSWG YR4 vs C++17 | **Yes** | Pure-LH $4\nu$ `+19.90%` per identical channel vs `H->4e` `+10.31%` in YR4; chiral weight predicts `+10.17%`. |
| `A10` | `2602.18611v2` Table 0.9.2 | No | Gaussian 95% CL `0.1366` (Scen 2) / `0.1179` (Scen 3) consistent with printed `< 13%`. |
| `A11` | PDG 2026 `S044` vs tree $G_F$ | **Yes** | PDG $\mathrm{BR}(Z\to\mathrm{inv})=0.20000$ vs tree `0.19942` gives `+0.291%` $\rho_Z$ (`+0.583%` $\rho_Z^2$ on $H\to 4\nu$). |
| `A12` | `2607.09861v1` Secs. 3.4–3.5 | No | $\Gamma_{H,\mathrm{tot}}$ implies `0.240`/`0.144` vs reported `0.27`/`0.17` (no direct $H\to\mathrm{inv}$). |
| `A13` | `2301.10731v2`, `2303.01214v2` | No | Stated gains `22%`, `4%`, `20%` match `22.33%`, `3.75%`, `20.00%`. |
| `A14` | `rpp2026-rev-higgs-boson.pdf` p. 68 | **Yes** | Sec. 11.4.3.1 labels `10.7%` (ATLAS) and `15%` (CMS) as "Run 2 results"; both include Run 1 (Run 2 only: `11.3%`, `16%`). |
| `A15` | `rpp2026-rev-higgs-boson.pdf` p. 35 | **Yes** | Eq. (11.21) quotes CMS `[239]=2602.18611` as 95% CL `BRinv<12%, BRundet<11%`, whereas `2602.18611v1` and `v2` both print `<13%, <21%` (`|\kappa_V|\le 1`) and `<13%, <25%` (off-shell); `0.00+0.11` is the 68% CL edge in Table 0.9.2. Also `[255]=2207.00092` is superseded by `2608.07332v1`. |
| `A16` | `2209.13128v2` Fig. 29 (p. 79) | No | Confirms only FCC-hh (`0.025%`) probes below SM $4\nu$ (`0.226×` SM, `8.68σ`); CEPC/FCC-ee$_{240}$/ILC$_{250}$ sits at `2.71×` SM. |

Manual-reading-only items `M1`–`M6` are cataloged in `sources.md` and `data/certificates.json` (covering `2608.07332v1`, `2602.18611v2`, `2609.24527v1`, PDG 2026 `S126`/`S044`/`S043`, `2209.13128v2`, and `hep-ph/0604011`).

---

## Honest Limitations

1. **No new collider data or full NLO EW Monte Carlo:** `H -> 4nu` uses tree-level complex-mass-scheme amplitudes plus 4-body Pauli interference; residual $\mathcal{O}(\alpha)$ EW corrections (`Prophecy4f`, $\sim 2\%$) and exact experiment-level nuisance-parameter correlation matrices are not simulated.
2. **Approximate inter-experiment correlation:** The ATLAS+CMS combination uses published Gaussian summaries scanned over $\rho \in [0, 0.5]$ rather than combined Run 1+2 RooFit workspaces.
3. **Relic density benchmark:** The C++17 Gondolo–Gelmini solver uses a leading-order SM off-shell Higgs width anchored to $\Gamma_H^{\mathrm{SM}}(m_H)$ (ratio `0.00389 / 0.00411` prior to anchoring), intended as a transparent benchmark rather than a full `micrOMEGAs` replacement.
4. **No observation claim:** With $\mathcal{B}_{95}^{\mathrm{obs}} / \mathcal{B}_{4\nu}^{\mathrm{SM}} \approx 96$–$105\times$ and $Z_{\mathrm{vs}\,4\nu} = 1.66$–$2.05\sigma$, PC-1496 remains open.
