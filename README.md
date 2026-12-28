# PC-1496 — Invisible Decays of the 125 GeV Higgs Boson vs. the Standard Model $H \to ZZ^* \to 4\nu$ Prediction

This repository presents a **partial result** for Physics Commons problem **PC-1496** (*An excess of invisible decays of the 125 GeV Higgs boson*: *"Is the fraction of invisible Higgs decays larger than the neutrino prediction?"*, `arXiv:2209.13128v2`, `arXiv:2301.10731v2`, PDG 2026 `rpp2026-rev-higgs-boson.pdf`).

## Honest Scope

This submission does **not** observe an excess of invisible Higgs decays over the Standard Model neutrino prediction $\mathcal{B}(H \to ZZ^* \to 4\nu) \approx 0.11\%$, and does **not** exclude or confirm a BSM contribution in the $0.1\%$–$1\%$ window. Current LHC Run 1+2 direct limits sit roughly two orders of magnitude above the SM $4\nu$ rate; resolving $\mathcal{B}_{4\nu}^{\mathrm{SM}}$ requires future high-energy facilities (e.g., FCC-ee/eh/hh, as summarized in Snowmass 2021 `arXiv:2209.13128v2` Fig. 29). Prior submission check on `OpenRSI-Foundation/physics-commons` (`per_page=100`, `incomplete_results=false`): **none** found for `PC-1496`, `PC-001496`, or `"invisible" Higgs in:title`.

## Summary of Results

- **Theorem 1 — First-Principles SM $H \to ZZ^* \to 4\nu$ Prediction & Scheme Audit:** Exact explicit $4\times 4$ chiral Dirac traces confirm $|\mathcal{M}_{\mathrm{dir}}|^2 = 4 s_{13} s_{24}$ and strictly **constructive** identical-flavor Pauli interference ($+1$). Our 80-dps `python-flint` Arb Keung–Marciano NWA calculation matches the 80-dps `mpmath` 1D integral to `9.70e-71` relative (`BR = 0.08513%`), while our zero-dependency ISO C++17 (`cpp/higgs_4nu.cpp`) endpoint-regularized 2D Gauss–Legendre solver converges to `6.14e-7` relative and confirms exact tree-level equality between Running-Width and Complex-Mass schemes (`4.260599577e-6 GeV`, `0.10379%`, identical to all 10 printed digits). Using conditional 100%-acceptance 2-channel balance-heuristic MIS (`2,000,000/2,000,000` accepted), identical-flavor Pauli interference adds **`+2.8267e-7 ± 4.52e-9 GeV` (`+6.634%` total; `+19.90%` per identical flavor)**, giving a hybrid tree-level CMS prediction of $\mathcal{B}(H \to ZZ^* \to 4\nu) = \mathbf{0.11067\% \pm 0.00011\%_{\mathrm{MC}}}$ ($\pm 1.70\%$ parametric uncertainty from $m_H, m_Z, \Gamma_Z, \Gamma_H^{\mathrm{SM}}$; PDG $\rho_Z^2$ shift `+0.583%`; neutrino-mass correction $\le 1.73\times 10^{-24}$).
- **Theorem 2 — Exact CCGV $\mathrm{CL}_s$ Inversion, ATLAS+CMS Combination & Excess Test:** Inverting `arXiv:1007.1727` reproduces ATLAS `2301.10731v2` Table 1 ($\hat{\mathcal{B}} = +0.0391$ vs `+0.04 ± 0.04`; 90% CL `0.0940` vs `0.093`; Brazil band matches unbounded $q_\mu$ to `0.13%`/`0.86%`) and CMS `2303.01214v2` ($\hat{\mathcal{B}} = +0.0824$ vs `+0.08 ± 0.04`). A non-overlapping GLS combination across inter-experiment correlation $\rho \in [0, 0.5]$ yields $\hat{\mathcal{B}}_{\mathrm{inv}} = 0.0592 \pm 0.0283$ (`< 0.1061` obs, `0.0555` exp, $Z_{\mathrm{SM}} = +2.05\sigma$, $p_0 = 0.0200$) at $\rho = 0$ down to $0.0585 \pm 0.0347$ (`< 0.1163` obs, $Z_{\mathrm{SM}} = +1.66\sigma$, $p_0 = 0.0489$) at $\rho = 0.5$ — a **mild, non-significant fluctuation**, consistent with 2026 global fits (`arXiv:2608.07332v1`, `arXiv:2602.18611v2`) and Gfitter 2026 indirect EWPO+Higgs bounds (`arXiv:2607.09861v1`). Reaching $\mathcal{B}_{4\nu}^{\mathrm{SM}}$ requires `2,514×` (`95%` CL) to `16,359×` (`5σ`) stat-only luminosity, well past ATLAS's stated systematic floor (`6.67%`).
- **Theorem 3 — Higgs-Portal Dark Matter Bounds & Thermal Relic Funnel:** Exact SymPy-verified $\sigma_{\mathrm{SI}}^{\chi N} / \Gamma(H\to\chi\chi)$ ratios (scalar, Majorana, Dirac $= \frac{1}{2}$ Majorana, vector; pseudoscalar $\beta^1/\beta^3$ enhancement `2.77×` at `50 GeV` and `12.45×` at `60 GeV`) reproduce ATLAS `2301.10731v2` Sec. 5 90% CL endpoints (`5.22e-46 cm^2` scalar at `50 GeV`, `2.77e-47 cm^2` Majorana at `1 GeV`, `1.23e-54 cm^2` vector at `0.1 GeV`). A C++17 Gondolo–Gelmini thermal relic solver (`sv_rel_res < 8e-12`) shows real-scalar Higgs-portal DM falls below the SM $4\nu$ floor for $m_S \gtrsim 58\,\mathrm{GeV}$.
- **Theorem 4 — Primary-Source Audit (`16` dynamic checks, `6` flagged, `6` manual items):** Flags real published discrepancies/updates including PDG 2026 `rpp2026-rev-higgs-boson.pdf` Sec. 11.4.3.1 (p. 68) labeling Run 1+2 limits as "Run 2 results" (`A14`), PDG 2026 Eq. (11.21) (p. 35) quoting CMS `[239]=2602.18611` as `BRinv < 12%, BRundet < 11%` (95% CL) vs `< 13%, < 21%`/`< 25%` in `2602.18611v1/v2` (`A15`), the `mH = 125.09` vs `125.38 GeV` `+2.66%` YR4 threshold shift (`A8`), and the chiral `H->4e` vs `H->4nu` Pauli-interference check (`+10.17%` predicted vs `+10.31%` YR4, `A9`).

## Repository Layout

- `proof.md` — complete derivations, numerical tables, and honest limitations
- `sources.md` — primary-source inventory and audit summary
- `log.md` — chronological research, bug-catch, and verification log
- `cpp/higgs_4nu.cpp` — zero-dependency ISO C++17 4-body $H\to 4\nu$ + 2D GL + Gondolo–Gelmini solver
- `scripts/compute_all.py` — SymPy + 80-dps `python-flint` Arb / `mpmath` certificate generator
- `data/certificates.json`, `data/cpp_results.json` — deterministic computational outputs
- `verify.py`, `verify.sh` — independent verifier (refuses `-O`/`PYTHONOPTIMIZE=1`, checks SHA-256 manifest, live-recompiles C++17)
- `tamper_test.py` — 27-test adversarial tamper suite
- `manifest.json` — `pc-manifest/1` SHA-256 file inventory
- `trace/events.jsonl` — redacted `pc-trace/1` timestamped research trajectory

## Reproducing

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

Requires Python 3.10+ (`sympy`, `mpmath`, `python-flint`) and `g++` (C++17). No third-party PDFs or `.tex` sources are redistributed.
