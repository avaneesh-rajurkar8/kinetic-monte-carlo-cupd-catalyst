# Multiscale In-Silico Optimization of Bimetallic Cu/Pd Catalysts for Selective Furfural Hydrogenation

A four-scale computational catalysis screening framework coupling **atomic surface topology**, **unscaled Eyring–Gillespie Kinetic Monte Carlo (KMC)** with dynamic $\text{H}^*$ spillover depletion, **native bitstring Genetic Algorithm (GA)** techno-economic optimization, a **1D carbon-conserving RK2 packed-bed reactor (PFR)**, and **Monte Carlo Uncertainty Quantification (UQ) / Design for Six Sigma (DFSS)** robustness analysis.

## Key Outcomes (Locked End-to-End Run)

* **Dilute Ordered Economic Optimum (`18.8% Pd`):** Under November 2026 spot metal molar pricing ($M_{\text{Pd}} = 3842\times\text{Cu}$), the Cost-Opt GA discovers an ordered dilute surface (`12/64` Pd atoms per periodic supercell) with zero $\ge 4$-atom Pd clusters.
* **Macroscopic Reactor Performance (`z = 1.0 m`, RK2 PFR):** Achieves **$98.95\%$ furfural conversion**, **$100.00\%$ furfuryl alcohol (FOL) selectivity**, **$98.95\%$ single-pass yield**, and **$0.00\%$ bed-averaged coking** with machine-precision carbon conservation ($4.44 \times 10^{-16}$ residual), outperforming a composition-matched `18.8% Pd` disordered alloy ($93.78\%$ yield, $0.71\%$ coking).
* **Topological Robustness Under Disorder ($N = 400$ CRN Ensemble):** Under $2.0\%$ Kawasaki Pd–Cu atomic swaps and coupled thermal/pressure jitter ($\sigma_T = 2.5\,\text{K}$, $\sigma_P = 5\%$), the dilute `18.8% Pd` Cost-Opt motif exhibits **$45\times$ less coking** than the denser `35.9% Pd` unconstrained kinetic optimum ($0.01\%$ vs. $0.45\%$) and **$81\times$ less coking** than fresh `18.8% Pd` disordered batches ($0.01\%$ vs. $0.81\%$).
* **Variance Decomposition:** Intrinsic KMC sampling accounts for only **$5.4\%$** of total economic variance ($\sigma_{\text{KMC}} = \pm 12.37$ vs. $\sigma_{\text{tot}} = \pm 53.30$); the remaining **$94.6\%$** stems from physical process disturbances, identifying reactor thermal control—not further atomic tuning—as the primary lever for break-even reliability.

---

## Multiscale Architecture

The pipeline links four distinct length and decision scales across a single standardized $t_{\text{sim}} = 1.0\,\text{ms}$ physical aging window:

1. **Atomic Surface Geometry (`surface_geometry.m`):** Maps an $8 \times 8$ binary unit supercell (64 decision variables) onto a periodic $64 \times 64$ lattice ($4,096$ active sites), computing 4-neighbor von Neumann Pd coordination ($n_{\text{Pd}}$), $\ge 4$-atom Pd ensemble masks, and a periodic $5 \times 5$ distance-weighted $\text{H}^*$ spillover supply–demand field.
2. **Stochastic Microkinetics (`kmc_engine.m`):** Executes an unscaled Eyring–Gillespie KMC engine with $O(N)$ row-sum event selection, Hertz–Knudsen impingement rates, physical steric sticking coefficients, and real-time $\text{H}^*$ spillover depletion whenever a Pd cluster irreversibly cokes.
3. **Evolutionary Topology Design (`optimize_catalyst.m`, `optimize_catalyst_cost.m`):** Runs MATLAB's native `'bitstring'` GA with stratified initialization ($10\%\text{–}55\%\,\text{Pd}$) and paired Common Random Numbers (CRN) to contrast an unconstrained kinetic benchmark (**Perf-Opt**) against a market-grounded techno-economic design (**Cost-Opt**).
4. **Macroscopic Reactor & UQ Validation (`pfr_simul.m`, `six_sigma_benchmark.m`):** Integrates KMC rates along a 20-zone isothermal 1D packed-bed reactor via a 2nd-order Midpoint (RK2) solver, then audits out-of-sample reliability across $N = 400$ perturbed realizations.

---

## Microkinetic & Surface Physics

### Coupled Catalytic Mechanisms
* **Geometric Ensemble Control:** Selective aldehyde hydrogenation ($\text{Furfural} \to \text{FOL}$) occurs via upright $\eta^1\text{-O}$ adsorption on Cu sites. Flat $\eta^5$ ring adsorption—leading to over-hydrogenation (tetrahydrofurfuryl alcohol, THFA) or irreversible coking—requires $\ge 4$-atom Pd clusters (`is_Pd & n_Pd_neighbors >= 3`).
* **Electronic Ligand & BEP Volcano Effects:** On Cu sites, the hydrogenation activation barrier follows a Sabatier/Brønsted–Evans–Polanyi (BEP) volcano with a unique minimum strictly at $n_{\text{Pd}} = 2$, while adsorption strength increases linearly with Pd coordination:

| Cu Pd-Coordination ($n_{\text{Pd}}$) | 0 | 1 | **2 (Volcano Peak)** | 3 | 4 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Hydrogenation Barrier $E_{\text{rxn}}$ (eV)** | 0.90 | 0.81 | **0.795** | 0.83 | 0.98 |
| **Desorption Barrier $E_{\text{des}}$ (eV)** | 0.76 | 0.775 | **0.79** | 0.805 | 0.82 |

* **Dynamic $\text{H}^*$ Spillover Field:** Local atomic hydrogen availability is modeled via a periodic $5 \times 5$ kernel (nearest neighbor $= 1.0$, diagonal next-nearest $= 0.5$, second cardinal $= 0.25$) feeding a Michaelis–Menten saturation law:
  $$\eta_{\text{spill}} = \frac{r}{K_m + r}, \qquad r = \frac{H_{\text{supply}}}{H_{\text{demand}} + 0.5}, \qquad K_m = 0.08$$
  Whenever a Pd cluster cokes (`state = -1`), the center atom and its bonded uncoked Pd neighbors are deactivated and subtracted immediately from `H_supply`, dynamically reducing hydrogenation rates on surrounding Cu sites.
* **Unscaled Kinetics & Strict Metric Separation:** All rates use pure Eyring pre-factors ($\nu = k_B T / h$) without artificial quasi-equilibrium scaling ($\alpha_{\text{QE}}$) or coking multipliers. Nominal inlet conditions are $T = 443.15\,\text{K}$ ($170\,^\circ\text{C}$), $P_{\text{furf}} = 0.05\,\text{bar}$, $P_{\text{H}_2} = 1.00\,\text{bar}$, and $A_{\text{site}} = 1.0 \times 10^{-19}\,\text{m}^2$ with steric sticking coefficients $S_{0,\text{Cu}} = 1.0 \times 10^{-3}$, $S_{0,\text{Pd,furf}} = 2.0 \times 10^{-3}$, and $S_{0,\text{Pd,FOL}} = 1.5 \times 10^{-3}$. Pd cluster barriers are $E_{\text{des,Pd}} = 0.92\,\text{eV}$, $E_{\text{THFA}} = 0.82\,\text{eV}$, and $E_{\text{coke}} = 0.87\,\text{eV}$. Continuous catalytic product selectivity $S_{\text{FOL}} = N_{\text{FOL}} / (N_{\text{FOL}} + N_{\text{THFA}})$ is tracked strictly independently from finite site deactivation ($\theta_{\text{coke}}$).

---

## Techno-Economic Objective Formulation

While `optimize_catalyst.m` maximizes unconstrained kinetic activity ($\text{TOF}_{\text{FOL}} \cdot S_{\text{FOL}}^4 - 500\,\theta_{\text{coke}}$), `optimize_catalyst_cost.m` maximizes normalized net economic profit per site-second grounded in November 2026 spot metal molar prices ($\text{Pd} = \$3,005.77/\text{mol}$, $\text{Cu} = \$0.7824/\text{mol}$):

$$\Pi = R_{\text{FOL}}\,\text{TOF}_{\text{FOL}} - C_{\text{waste}}\,\text{TOF}_{\text{THFA}} - C_{\text{coke,site}}\,\theta_{\text{coke}} - w_{\text{capex}}\Big[C_{\text{Cu}}(1 - x_{\text{Pd}}) + M_{\text{Pd}}\,x_{\text{Pd}}\Big]$$

| Parameter | Value | Basis / Definition |
| :--- | :---: | :--- |
| $R_{\text{FOL}}$ | `1.00` | Normalized gross margin per mol FOL ($\$0.0254/\text{mol}$) |
| $C_{\text{waste}}$ | `5.37` | Lost furfural feedstock value per mol THFA ($\$0.1365 / \$0.0254$) |
| $C_{\text{coke,site}}$ | `2500.0` | Downtime and regeneration penalty applied to $\theta_{\text{coke}}$ |
| $C_{\text{Cu}}$ / $M_{\text{Pd}}$ | `1.00` / `3842.0` | Undiscounted Nov 2026 atomic spot molar ratio ($\text{Pd}/\text{Cu}$) |
| $w_{\text{capex}}$ | `1.035` | Spot amortization weight (`1.15`) $\times$ single $10\%$ bulk volume discount (`0.90`) |

---

## Macroscopic 1D Packed-Bed Reactor Validation (RK2)

`pfr_simul.m` couples the converged `18.8% Pd` Cost-Opt catalyst and a composition-matched `18.8% Pd` random alloy into an isothermal 1D packed-bed reactor ($L = 1.0\,\text{m}$, $N_{\text{zones}} = 20$, $F_{\text{furf},0} = 1.00\,\text{mol/s}$, $F_{\text{H}_2,0} = 20.00\,\text{mol/s}$, $P_{\text{tot}} = 1.05\,\text{bar}$, $N_{\text{sites,bed}} = 4.5 \times 10^{-3}\,\text{mol sites}$). Each zone is integrated with a 2nd-order Midpoint (RK2) method over a verified $1.0\,\text{ms}$ window (`max_steps = 500000`), deducting FOL readsorption strictly from $F_{\text{FOL}}$ and excluding finite surface-titration coke from continuous gas-phase molar balances.

| Outlet Metric ($z = 1.0\,\text{m}$, RK2) | GA-Optimized (`Cost-Opt`) | Composition-Matched Disordered Alloy |
| :--- | :---: | :---: |
| **Pd Loading** | `18.8%` | `18.8%` |
| **Furfural Conversion ($X$)** | **`98.95%`** | `96.39%` |
| **FOL Selectivity ($S_{\text{FOL}}$)** | **`100.00%`** | `97.29%` |
| **FOL Single-Pass Yield ($Y$)** | **`98.95%`** | `93.78%` |
| **Bed-Averaged Coked Sites** | **`0.00%`** | `0.71%` |
| **Carbon Balance Residual** | `4.44e-16` | `3.33e-16` |

---

## Uncertainty Quantification (UQ) & Topological Robustness

Deterministic optimization on pristine, defect-free lattices can yield fragile surface motifs that degrade sharply under synthesis imperfections or reactor drift. To quantify out-of-sample robustness, all three catalyst architectures were evaluated across an $N = 400$ paired Monte Carlo ensemble using Common Random Numbers (CRN) under coupled structural and operating perturbations:

* **Structural Disorder:** $2.0\%$ composition-preserving Kawasaki Pd–Cu atomic swaps applied to both GA-optimized blueprints (isolating topological sensitivity at fixed metal loading and CapEx), benchmarked against independent fresh disordered-alloy realizations per batch at $18.8\%\,\text{Pd}$.
* **Operating Perturbations:** Isothermal drift $\Delta T \sim \mathcal{N}(0,\,2.5\,\text{K})$ and total pressure fluctuations $\Delta P / P \sim \mathcal{N}(0,\,5\%)$.
* **Reliability Criteria:** Product selectivity $S_{\text{FOL}} \ge 95\%$, coked site fraction $\theta_{\text{coke}} \le 1.0\%$ at $t = 1.0\,\text{ms}$, and commercial break-even net profit $\Pi \ge 0$.

### Perturbed Ensemble Summary ($N = 400$)

Failure bounds ($p_{\text{fail},95}$) report the exact one-sided $95\%$ Clopper–Pearson upper confidence limit on threshold violation probability—avoiding Gaussian tail extrapolation on bounded, skewed observables ($S_{\text{FOL}}$ and $\theta_{\text{coke}}$).

| Catalyst Architecture | Mean TOF ($\text{s}^{-1}$) | Metric & Threshold | Ensemble Mean $\pm$ SD | Empirical Compliance | 95% Upper Failure Bound ($p_{\text{fail},95}$) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Cost-Opt GA** ($18.8\%\,\text{Pd}$) | $758.9 \pm 53.2$ | Selectivity ($\ge 95\%$) | $99.99 \pm 0.03\%$ | $400/400$ ($100.0\%$) | $0.75\%$ |
| | | Coking ($\le 1.0\%$) | $0.01 \pm 0.03\%$ | $400/400$ ($100.0\%$) | $0.75\%$ |
| | | Net Profit ($\ge 0$) | $+12.01 \pm 53.30$ | $231/400$ ($57.8\%$) | $46.47\%$ |
| **Perf-Opt GA** ($35.9\%\,\text{Pd}$) | $1088.1 \pm 75.2$ | Selectivity ($\ge 95\%$) | $99.63 \pm 0.15\%$ | $400/400$ ($100.0\%$) | $0.75\%$ |
| | | Coking ($\le 1.0\%$) | $0.45 \pm 0.19\%$ | $399/400$ ($99.8\%$) | $1.18\%$ |
| | | Net Profit ($\ge 0$) | $-374.65 \pm 74.49$ | $0/400$ ($0.0\%$) | $100.00\%$ |
| **Random Alloy** ($18.8\%\,\text{Pd}$) | $592.7 \pm 43.5$ | Selectivity ($\ge 95\%$) | $98.69 \pm 0.44\%$ | $400/400$ ($100.0\%$) | $0.75\%$ |
| | | Coking ($\le 1.0\%$) | $0.81 \pm 0.27\%$ | $302/400$ ($75.5\%$) | $28.30\%$ |
| | | Net Profit ($\ge 0$) | $-216.16 \pm 46.09$ | $0/400$ ($0.0\%$) | $100.00\%$ |

*Note: `six_sigma_benchmark.m` also outputs Design for Six Sigma (DFSS) process-capability metrics—ISO 22514 percentile $P_{pk}$ for bounded observables (`Cost-Opt`: $24.70$ selectivity, $5.22$ coking; `Perf-Opt`: $8.80$, $0.88$; `Random`: $2.31$, $0.24$), Gaussian $P_{pk}$ for profit (`0.08`, `-1.68`, `-1.56`), and Clopper–Pearson $95\%$ UCL in DPMO ($p_{\text{fail},95} \times 10^6$, e.g., $7,461.4$ DPMO at $0/400$ failures).*

### Key UQ Findings
* **Defect-Induced Percolation:** Both GA motifs exhibit $0.00\%$ coking when pristine, yet diverge sharply under $2\%$ atomic disorder. Because the $35.9\%\,\text{Pd}$ Perf-Opt surface sits near the percolation threshold for $\ge 4$-atom Pd clusters, minor swaps produce $45\times$ higher mean coking ($0.45\%$ vs. $0.01\%$) than the dilute $18.8\%\,\text{Pd}$ Cost-Opt surface.
* **Pure Ordering Gain at Fixed Composition:** Comparing Cost-Opt against fresh disordered batches at identical $18.8\%\,\text{Pd}$ loading (identical metal CapEx of $746.4$ units) isolates pure atomic topology: ordering raises mean TOF by $+28.0\%$, suppresses coking by $81\times$ ($0.01\%$ vs. $0.81\%$), lifts profit by $+228.2$ units, and eliminates the $24.5\%$ coking-threshold failure rate observed in random alloys ($p_{\text{fail},95}$ drops from $28.30\%$ to $0.75\%$).
* **Variance Decomposition (Stochastic vs. Physical Uncertainty):** A zero-perturbation control ensemble ($N = 40$) on the Cost-Opt catalyst yields an intrinsic Gillespie KMC profit standard deviation of $\sigma_{\text{KMC}} = \pm 12.37$ units against total perturbed spread $\sigma_{\text{tot}} = \pm 53.30$ units. Intrinsic stochastic sampling accounts for only $5.4\%$ of total variance ($\sigma_{\text{KMC}}^2 / \sigma_{\text{tot}}^2$), confirming that $94.6\%$ of economic variance is driven by physical process disturbances—primarily Arrhenius sensitivity to $\pm 2.5\,\text{K}$ thermal drift. Improving break-even reliability beyond $57.8\%$ therefore hinges on tighter reactor temperature control rather than further atomic tuning.

---

## Repository Structure & Reproduction

### File Overview
| File | Role |
| :--- | :--- |
| `surface_geometry.m` | Periodic $64 \times 64$ lattice construction, $n_{\text{Pd}}$ coordination, Pd cluster mask, and $5 \times 5$ $\text{H}^*$ spillover fields |
| `kmc_engine.m` | Unscaled Eyring–Gillespie KMC engine with row-sum selection and dynamic spillover depletion on coking |
| `optimize_catalyst.m` | Unconstrained kinetic bitstring GA (`Perf-Opt`) $\to$ saves `optimal_catalyst.mat` |
| `optimize_catalyst_cost.m` | Market-grounded techno-economic bitstring GA (`Cost-Opt`) $\to$ saves `optimal_catalyst_cost.mat` |
| `pfr_simul.m` | 20-zone carbon-conserving RK2 packed-bed reactor $\to$ saves `pfr_results.mat` |
| `six_sigma_benchmark.m` | $N = 400$ paired CRN UQ/DFSS robustness audit $\to$ saves `six_sigma_results.mat` |

### Requirements & Execution Order
* **Environment:** MATLAB (R2021b or newer recommended) with **Global Optimization Toolbox** (`ga`) and **Parallel Computing Toolbox** (`parfor` / `parpool`).
* **Full End-to-End Run:**
  ```matlab
  optimize_catalyst
  optimize_catalyst_cost
  pfr_simul
  six_sigma_benchmark
  ```
* Saved `.mat` artifacts (`optimal_catalyst.mat`, `optimal_catalyst_cost.mat`, `pfr_results.mat`, `six_sigma_results.mat`) are committed from the exact final run reported above. To reproduce only the reactor and UQ benchmarks from the locked motifs, run `pfr_simul` and `six_sigma_benchmark` directly.

---

## Model Assumptions & Scope

This repository is designed as an **in-silico multiscale screening and methodology framework**, not an *ab initio* predictor of experimental turnover frequencies. Key modeling boundaries include:

* **Semi-Empirical Kinetics:** Activation barriers, BEP volcano curvature, and steric sticking coefficients are physically motivated semi-empirical parameterizations rather than DFT-computed transition states. Conclusions are trend-wise and mechanistically rigorous rather than quantitatively predictive of a specific single-crystal facet.
* **Static Alloy & Mean-Field Spillover:** Adsorbates do not explicitly diffuse across sites, $\text{H}^*$ availability is represented via a dynamically updated local mean-field kernel rather than explicit H hopping, and metal atoms remain immobile (neglecting adsorbate-induced Pd surface segregation over long time-on-stream).
* **Early-Aging $1.0\,\text{ms}$ Snapshot:** Standardizing all modules to $t_{\text{sim}} = 1.0\,\text{ms}$ ensures strict apples-to-apples comparisons across GA, PFR, and UQ runs. At $443\,\text{K}$, the mean unscaled coking lifetime of an active Pd cluster is $\sim 1.25\,\text{ms}$; over much longer durations without a regeneration step, irreversible coking would eventually extinguish all Pd clusters and THFA activity.
* **Synthesizability of Arbitrary $8 \times 8$ Motifs:** The GA explores unconstrained binary periodic patterns without a thermodynamic mixing-enthalpy penalty. Extending the objective with a cluster-expansion formation energy term is the natural next step toward thermodynamically accessible intermetallics or single-atom alloys.
* **Isothermal 1D Plug Flow & Amortized CapEx:** Furfural hydrogenation is exothermic; industrial fixed beds require non-isothermal energy balances and intraparticle transport models. Similarly, while relative metal/feedstock ratios ($M_{\text{Pd}} = 3842$, $C_{\text{waste}} = 5.37$) come directly from spot prices, the amortization factor (`w_capex_spot = 1.15`) is a calibrated screening weight rather than a plant-specific depreciation schedule.
