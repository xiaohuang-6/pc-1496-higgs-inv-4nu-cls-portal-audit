# PC-1496 — Invisible Decays of the 125 GeV Higgs Boson vs. the Standard Model $H \to ZZ^* \to 4\nu$ Prediction

This repository presents a **partial result** for Physics Commons problem **PC-1496** (*An excess of invisible decays of the 125 GeV Higgs boson*: *"Is the fraction of invisible Higgs decays larger than the neutrino prediction?"*, `arXiv:2209.13128v2`, `arXiv:2301.10731v2`, PDG 2026 `rpp2026-rev-higgs-boson.pdf`).

## Honest Scope

This submission does **not** observe an excess of invisible Higgs decays over the Standard Model neutrino prediction $\mathcal{B}(H \to ZZ^* \to 4\nu) \approx 0.11\%$, and does **not** exclude or confirm a BSM contribution in the $0.1\%$–$1\%$ window. Even after combining direct Run 1+2 ATLAS+CMS profile likelihoods with non-overlapping 2026 EWPO+visible-Higgs constraints (Gfitter `arXiv:2607.09861v1`), bounds remain at $6.9\%$–$10.6\%$ (`63`–`96×` above SM $4\nu$); resolving $\mathcal{B}_{4\nu}^{\mathrm{SM}}$ requires future high-energy facilities (e.g., FCC-ee/eh/hh, Snowmass 2021 `arXiv:2209.13128v2` Fig. 29). Prior submission check on `OpenRSI-Foundation/physics-commons` (`per_page=100`, `incomplete_results=false`): **none** found for `PC-1496`, `PC-001496`, or `"invisible" Higgs in:title`.

## What Is New in Revision 1

1. **Exact vector-PDF profile-likelihood & channel-level combination (replacing rounded Gaussian summaries):** Extracted directly from CC-BY-4.0 publication ROOT vector PDFs (`ATLAS 2301.10731v2` Figs. 2(a)–2(b), `CMS 2303.01214v2` Fig. 7(b) plus unrounded HEPData `doi:10.17182/hepdata.137761`, and `Gfitter 2607.09861v1` Fig. 10 — zero direct $H\to\mathrm{inv}$ MET inputs), plus `ATLAS 2207.00092` HEPData `ins2104706` `Aux Fig. 24j`. Stored compactly in `data/profile_likelihoods.json` and independently re-verified in `verify.py`.
2. **Validated against every experiment's own published result & internal channels:** Exact NLL $\mathrm{CL}_s$ matches ATLAS `2301.10731v2` to `0.00043` (95% CL `0.10657` vs `0.107`) and `0.00022` (90% CL `0.09278` vs `0.093`), CMS unrounded HEPData `ins2637936` to `0.00064` (`0.15336` vs `0.154`, Brazil band $\le 0.86\%$), and all four Gfitter `2607.09861v1` Bayesian 95% CL bounds (`0.27, 0.17, 0.09, 0.07`) within `0.0062`. Channel-level NLL sums across all 10 ATLAS+CMS channels quantify internal systematic correlation shifts (`ATLAS Run 2`: `+0.006` in $\hat{\mathcal{B}}$, `+6.8%` upper 95% edge; `CMS`: $q(0)$ matches to `0.002`).
3. **Materially tightened bounds & corrected excess significance:**
   - *Direct model-independent Run 1+2 NLL (`ATLAS 2301` + `CMS 2303`, zero $\kappa_V$/EWPO assumptions):* Corrects the rounded-Gaussian excess downward from $Z_0 = 2.093\sigma$ to **$2.003\sigma$** ($Z_{\mathrm{SM}} = 1.971\sigma$, $p_0 = 0.0244$, **`+22%`** higher) due to CMS's true likelihood width (`+0.0434/-0.0430`, `exp = 0.084` vs rounded `0.08`). Multiplicative shared theory/luminosity nuisance profiling ($f_{\mathrm{th}} = 2.2\%$–$5.0\%$) leaves $Z_0 = 2.0033\sigma$ strictly invariant and moves `UL95_obs` by only `+0.00016` to `+0.00088` (10× smaller than the old ad-hoc additive $\rho = 0.5$ scan). The direct `UL95_obs` itself stays `0.1060` (vs ATLAS `0.1066`, expected `0.0568`, `-26.3%`).
   - *Joint non-overlapping direct + indirect (`+ Gfitter 2607.09861v1`, with $\mathcal{B}_{\mathrm{undet}} \ge 0$ profiled FREE):* Strictly tightens the 95% CL bound to **`9.68%`** (`general`, all $\kappa_i$ free, $Z_0 = 1.80\sigma$), **`8.02%`** (`resolved`, no $|\kappa_V|\le 1$, strictly tighter than *both* direct `10.60%` and Gfitter alone `8.44%`, $Z_0 = 1.73\sigma$, $p_0 = 0.0454$), and **`6.92%`** (`|κ_V| ≤ 1` visible Higgs rates, **`-34.7%`** below direct `10.60%`, `62.5×` SM $4\nu$, $Z_0 = 1.37\sigma$, $p_0 = 0.0909$), shifting by only `+0.0004`–`+0.0006` under a shared $f_{\mathrm{th}} = 4\%$ nuisance covering theory, luminosity, and $\kappa_V^2 = 1.018^{+0.024}_{-0.020}$. This tightens Higgs-portal DM SI bounds by `24.6%` (`resolved`) to `36.6%` (`|κ_V| ≤ 1`).
4. **Corrected Theorem 4 audit taxonomy & full independent `verify.py` verification:** Strictly separates **`2` genuine source discrepancies (`A14`, `A15`)** inside PDG 2026 `rpp2026-rev-higgs-boson.pdf` from **`4` physics/convention/statistical notes (`A7`, `A8`, `A9`, `A11`)** that are **not** errors in any source, fixes the stale `A9` note dynamically via f-string (`0.5112`, `+10.17%`), adds **`A17`–`A18`** dynamic likelihood-validation checks (`18` total `checked_by_calculation`, `6` `manual_reading_only`), and independently recomputes every numeric metric, category, and boolean flag inside `verify.py` (`38/38` adversarial tamper tests rejected).

## Summary of Results

- **Theorem 1 — First-Principles SM $H \to ZZ^* \to 4\nu$ Prediction & Scheme Audit:** Exact explicit $4\times 4$ chiral Dirac traces confirm $|\mathcal{M}_{\mathrm{dir}}|^2 = 4 s_{13} s_{24}$ and strictly **constructive** identical-flavor Pauli interference ($+1$). Our 80-dps `python-flint` Arb Keung–Marciano NWA matches 80-dps `mpmath` 1D quadrature to `9.70e-71` rel. (`BR = 0.08513%`). Our zero-dependency ISO C++17 (`cpp/higgs_4nu.cpp`) endpoint-regularized 2D Gauss–Legendre solver converges to `6.14e-7` rel. and confirms exact tree-level `RW == CMS` (`4.260599577e-6 GeV`, `0.10379%`, all 10 printed digits). Conditional 100%-acceptance 2-channel balance-heuristic MIS (`2,000,000/2,000,000` accepted) yields Pauli interference `+2.8267e-7 ± 4.52e-9 GeV` (`+6.634%` total; `+19.90%` per identical flavor), giving $\mathcal{B}(H \to ZZ^* \to 4\nu) = \mathbf{0.11067\% \pm 0.00011\%_{\mathrm{MC}}}$ ($\pm 1.70\%$ parametric uncertainty; PDG $\rho_Z^2$ `+0.583%`; $m_\nu$ correction $\le 1.73\times 10^{-24}$).
- **Theorem 2 — Exact Profile-Likelihood Combination (Direct + Joint Indirect) & Sensitivity Gap:** Validated ATLAS `2301.10731v2` + CMS `2303.01214v2` direct combination gives $\hat{\mathcal{B}} = +0.0590^{+0.0279}_{-0.0300}$, `CL_s` 95% obs `0.1060` (exp `0.0568`), $Z_0 = 2.003\sigma$, $Z_{\mathrm{SM}} = 1.971\sigma$ (`p_0 = 0.0244`), ATLAS–CMS LRT compatibility `0.733σ` (`p = 0.464`). Joint non-overlapping combination with Gfitter `2607.09861v1` ($\mathcal{B}_{\mathrm{undet}} \ge 0$ free) tightens 95% CL bounds to **`9.68%`** (`general`), **`8.02%`** (`resolved`, `Z_0 = 1.73σ`), and **`6.92%`** (`|κ_V| ≤ 1`, `Z_0 = 1.37σ`, `p_0 = 0.0909`). Stat-only luminosity to probe $\mathcal{B}_{4\nu}^{\mathrm{SM}}$ (from unrounded direct $\sigma_0 = 0.02896$) is `2,630×` (95% CL), `6,163×` ($3\sigma$), or `17,119×` ($5\sigma$), far beyond ATLAS's systematic floor (`6.67%`).
- **Theorem 3 — Higgs-Portal Dark Matter Bounds & Thermal Relic Funnel:** Exact SymPy-verified $\sigma_{\mathrm{SI}}^{\chi N} / \Gamma(H\to\chi\chi)$ ratios reproduce ATLAS `2301.10731v2` Sec. 5 90% CL endpoints (`5.22e-46 cm^2` scalar `50 GeV`, `2.77e-47 cm^2` Majorana `1 GeV`, `1.23e-54 cm^2` vector `0.1 GeV`). Under joint `resolved` (`90% CL = 7.18%`) and `|κ_V| ≤ 1` (`90% CL = 6.10%`), scalar `50 GeV` bounds tighten to **`3.94e-46`** (`-24.6%`) and **`3.31e-46 cm^2`** (`-36.6%`). Our C++17 Gondolo–Gelmini solver (`sv_rel_res < 8e-12`) shows scalar Higgs-portal DM drops below SM $4\nu$ for $m_S \gtrsim 58\,\mathrm{GeV}$.
- **Theorem 4 — Primary-Source Audit (`18` dynamic checks, `2` genuine source discrepancies, `4` physics/convention notes, `6` manual items):** Flags **`A14`** (PDG 2026 Sec. 11.4.3.1 p. 68 mislabels Run 1+2 limits as "Run 2 results") and **`A15`** (PDG 2026 Eq. (11.21) p. 35 quotes CMS `[239]=2602.18611` as 95% CL `<12%, <11%` vs `<13%, <21%/25%` in `v1`/`v2`, and cites superseded ATLAS `[255]=2207.00092`). Reclassifies `A7`, `A8`, `A9` (note fixed dynamically: weight `0.5112`, `+10.17%` vs `+10.31%` YR4), and `A11` as non-error notes.

## Repository Layout

- `proof.md` — complete derivations, validation/combination tables, revision summary, and honest limitations
- `sources.md` — primary-source inventory, HEPData DOIs, and corrected audit summary
- `log.md` — chronological research, bug-catch, revision-1, and verification log
- `cpp/higgs_4nu.cpp` — zero-dependency ISO C++17 4-body $H\to 4\nu$ + 2D GL + Gondolo–Gelmini solver
- `scripts/compute_all.py` — SymPy + 80-dps `python-flint` Arb / `mpmath` + profile-likelihood certificate generator
- `data/profile_likelihoods.json` — compact extracted CC-BY-4.0 vector-PDF & HEPData NLL coordinate tables
- `data/certificates.json`, `data/cpp_results.json` — deterministic computational outputs
- `verify.py`, `verify.sh` — independent verifier (refuses `-O`/`PYTHONOPTIMIZE=1`, verifies SHA-256 manifest, live-recompiles C++17, recomputes all NLL combinations & all 18 audit checks/categories/flags)
- `tamper_test.py` — 38-test adversarial tamper suite
- `manifest.json` — `pc-manifest/1` SHA-256 file inventory
- `trace/events.jsonl` — redacted `pc-trace/1` timestamped research trajectory

## Reproducing

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

Requires Python 3.10+ (`sympy`, `mpmath`, `python-flint`) and `g++` (C++17). No third-party PDFs or `.tex` sources are redistributed.
