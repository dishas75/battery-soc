# Robustness of EKF-Based Battery State-of-Charge Estimation

A MATLAB simulation study of how an Extended Kalman Filter (EKF) estimates battery State of Charge (SoC), when it fails, and whether an adaptive version can fix it.

How robust is EKF-based SoC estimation to (A) a wrong initial SoC, (B) drift in battery resistance R0, and (C) current-sensor bias? Does adding R0 as an estimated state (adaptive EKF) recover performance?

## Background
SoC cannot be measured directly. Only terminal voltage and current are available, so SoC has to be estimated.

- **Coulomb counting (CC):** integrates current. Simple, but it needs the correct initial SoC and accumulates sensor error.
- **EKF:** combines a battery model with voltage measurements. It predicts the state, compares the predicted voltage with the measured one, and corrects the state using the Kalman gain.
- **Adaptive EKF (aEKF):** the EKF with R0 added as a third state (random walk), so resistance drift is estimated online.

## Model
1-RC Thevenin equivalent circuit (OCV source, series R0, parallel R1-C1), discretised with sample time dt = 1 s:

- z(k+1) = z(k) - eta * I * dt / Qn
- V1(k+1) = a * V1(k) + R1 * (1 - a) * I, with a = exp(-dt / (R1 * C1))
- Vt = OCV(z) - V1 - R0 * I

| Parameter | Value |
|---|---|
| Capacity Qn | 2.5 Ah |
| R0 | 0.05 ohm |
| R1 | 0.02 ohm |
| C1 | 2000 F |
| Voltage noise | 5 mV (std) |
| Current noise | 20 mA (std) |

The OCV curve is a smooth polynomial chosen for this study. The load is a pulsed, drive-cycle-like current with rests and regeneration (about 1.9 h, ~70% of capacity discharged).

## Hypotheses (written before running)
1. Coulomb counting cannot recover from a wrong initial SoC, while the EKF converges.
2. A fixed-parameter EKF degrades as R0 drifts; the adaptive EKF reduces that error.
3. Current-sensor bias makes CC error grow, while the EKF stays bounded thanks to voltage feedback.

## Method
Each experiment changes one factor at a time. Results are averaged over 10 Monte Carlo runs (fresh measurement noise each run). Metrics: RMSE of SoC (% points) and convergence time (last time the error is at least 2%).

## Results

### Baseline: wrong initial guess (0.5 vs true 0.9)
![Baseline](Baseline.png)

CC stays about 40% off for the entire run and even goes below 0% SoC. EKF and aEKF converge within about a minute.

### Robustness study
![Robustness](Robustness.png)

**A. Initial SoC error (EKF)**

| Initial guess | RMSE (%) | Convergence time (s) |
|---|---|---|
| 0.9 (correct) | 0.057 | 2.3 |
| 0.7 | 0.279 | 21.4 |
| 0.5 | 0.582 | 48.3 |
| 0.3 | 0.657 | 52.7 |

**B. R0 mismatch (true R0 scaled, filter assumes nominal)**

| R0 scale | EKF RMSE (%) | aEKF RMSE (%) |
|---|---|---|
| 1.0 | 0.058 | 0.063 |
| 1.2 | 0.912 | 0.063 |
| 1.5 | 2.282 | 0.070 |
| 2.0 | 4.590 | 0.100 |

**C. Current-sensor bias**

| Bias (A) | CC RMSE (%) | EKF RMSE (%) | aEKF RMSE (%) |
|---|---|---|---|
| 0 | 0.010 | 0.049 | 0.054 |
| 0.02 | 0.900 | 0.074 | 0.069 |
| 0.05 | 2.242 | 0.150 | 0.125 |
| 0.1 | 4.493 | 0.283 | 0.239 |

## Findings
1. **Hypothesis 1 confirmed.** CC never corrects a wrong start (constant ~40% error); the EKF converges, and convergence takes longer the larger the initial error (2 s to 53 s).
2. **Hypothesis 2 confirmed.** At 2x R0 the fixed EKF error grows from 0.06% to 4.6% RMSE, while the aEKF stays near 0.1%.
3. **Hypothesis 3 confirmed.** At 0.1 A bias, CC reaches 4.5% RMSE vs 0.28% for the EKF (about 16x lower).
4. **Trade-offs.** With no faults, CC is the most accurate (0.010% vs 0.049%), since the EKF passes some voltage noise into its estimate. The aEKF is slightly worse than the EKF when R0 does not drift (0.063% vs 0.058%), because estimating an extra parameter adds noise.
5. **aEKF does not fix sensor bias.** It only adapts R0, so its gain under bias is small (0.24% vs 0.28%).

## Limitations
- The simulated battery and the estimators share the same model structure, so results are optimistic.
- One current profile and 10 Monte Carlo runs per setting.
- R0 drift is a fixed scale factor, not a realistic temperature or aging curve.
- The OCV curve is synthetic, not measured from a real cell.

## Future work
- Validate on a public dataset (e.g., NASA or CALCE battery data).
- Add current-sensor bias as an extra EKF state.
- Model temperature-dependent R0 and capacity fade.
- Compare with UKF or an LSTM-based estimator.

## How to run
1. Install MATLAB (R2016b or newer; no toolboxes needed).
2. Download `soc_ekf_research.m`, open it, and click **Run**.
3. The three result tables print in the Command Window, and two figures open (Baseline and Robustness). Runtime is about a minute.

## Files
- `soc_ekf_research.m`: full simulation, estimators, and experiments
- `Baseline.png`, `Robustness.png`: result figures
- `README.md`: this file
