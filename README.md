# Data-Driven Unknown Input Observers for FDIA Detection in DC Microgrids

A from-scratch **MATLAB** reproduction of the data-driven attack-detection method in:

> G. Yang, L. Herrera, X. Yao, **"False Data Injection Attack Detection in DC Microgrids
> Based on Data-Driven Unknown Input Observers,"** *IEEE J. Emerg. Sel. Topics Power
> Electron.*, vol. 13, no. 3, pp. 3803–3816, Jun. 2025. doi:10.1109/JESTPE.2025.3539958

A bank of **unknown input observers (UIOs), built from input/output data alone — with no
knowledge of the line, converter, or controller parameters** — detects and *localizes*
false-data-injection (FDIA) attacks on the communication links of a four-DGU DC microgrid.
Reproduces the paper's simulation study (Section IV) end-to-end in pure MATLAB.

![Constant FDIA on link (2,1): detected and localized](figures/fig_fdia_21.png)

## The problem

A DC microgrid coordinates its distributed generation units (DGUs) with a consensus-based
secondary controller that exchanges node voltages and currents over a communication layer.
That layer is an attack surface: an FDIA injects false data into a link, fooling the
consensus controller into shifting the operating point (or destabilizing the grid).

Model-based detectors need every line/converter parameter; ML detectors need huge, attack-
labelled datasets. The data-driven UIO sits in between — it learns each DGU's model from a
short I/O record and decouples the unknown inputs, so its residual is **blind to load
changes but sharp to attacks**.

## What's implemented

| File | Contents |
|---|---|
| `params.m` | Table I electrical parameters; ring topology; 8 communication links |
| `primary_gains.m`, `dgu_ct.m` | Per-DGU 3-state model (Eq. 1–3); primary state-feedback by pole placement |
| `microgrid_model.m`, `simulate_microgrid.m` | 4-DGU interconnection (R-L tie-lines) + droop primary + consensus secondary control (Eq. 12–16); RK4 simulation |
| `identify_dgu.m` | Data-based model `[B\|A]=X₁·[U₀;X₀]⁺`, `C=Y₀·X₀⁺` via Willems' lemma (Eq. 8–10) |
| `design_uio.m`, `residual_normsq.m` | UIO design (Algorithm 1): input decoupling `H`, `A*`, gain `K₁` by pole placement **or** the SDP/LMI of Eq. 34–35 (YALMIP+MOSEK); residual generator |
| `run_experiments.m` | The four attack scenarios + figures |
| `selftests.m` | Module checks: identification vs the exact ZOH model, UIO stability |

**Pipeline:** simulate the microgrid → collect excited I/O data per DGU → identify each
data-based model → design one UIO per link → feed each UIO its received measurement →
flag any link whose residual ‖r‖² crosses the threshold.

## Reproduced results

Eight UIOs monitor the network; the detection threshold on ‖r‖² is **0.025** (chosen
below the attacked-link residual, as the paper selects T_att). Axes and attack timing match
the paper's Fig. 4–7.

| Scenario | Attacked link ‖r‖² | All other links | Figure |
|---|---|---|---|
| Load changes, **no attack** | — (max over *all* links = **4·10⁻¹⁰**) | below threshold | `fig_loadchange.png` |
| Constant FDIA on (2,1) | **0.045** (clean step, no overshoot) | ~10⁻²⁵ | `fig_fdia_21.png` |
| Sequential FDIA on (3,4) then (3,2) | **0.080 / 0.080** | ~10⁻²⁵ | `fig_fdia_multi.png` |
| Time-varying FDIA on (2,1) | band **~0.05–0.11** | ~10⁻²⁵ | `fig_fdia_timevarying.png` |

Key reproduced claims:
- **Localization** — under an FDIA on link (j,i), *only* that UIO's residual rises; the
  other seven stay at ~10⁻²⁵. Sequential attacks are localized without conflict.
- **No false alarms** — three load steps move the operating point but leave every residual
  at ~10⁻¹⁰ (the unknown-input decoupling works; the zoomed inset in `fig_loadchange.png`
  shows the tiny per-step bumps, ~8 decades below the threshold).
- **Data efficiency** — the data-based model matches the true (ZOH) model to ~10⁻⁶, and
  reproduces with the paper's **minimum of 11 samples** just as well as with 200.

![Load changes raise no alarm](figures/fig_loadchange.png)
![Sequential FDIAs, each localized](figures/fig_fdia_multi.png)
![Time-varying FDIA](figures/fig_fdia_timevarying.png)

## Scope & fidelity

Reproduced honestly at the **averaged control-model level** — the level at which the method
operates — not the converter-switching / OPAL-RT hardware-in-the-loop rig of Section V.

- All **Table I electrical parameters** are used as published.
- Integration is **RK4 at 20 µs**: the sub-mH tie-line inductances form a lightly-damped
  ~kHz L-C resonance with the node capacitors that the paper's forward Euler can't hold at
  this step. The data-based identification recovers the true sampled model regardless.
- The **secondary-control PI gains and coupling gain are not listed in the paper**; they are
  tuned here for clean voltage averaging and current sharing. The data-driven UIO never
  uses them — it only sees data.
- **Matching the paper's clean residual is a primary-control design choice** (the paper
  notes the primary gains "can be varied" per DGU): raising the primary-loop bandwidth
  (`BW` ≈ 3.5 in `run_experiments.m`) makes the 20 µs ZOH model mix the states enough to
  shrink the residual's *instantaneous attack feedthrough*, turning the onset into the
  paper's "small delay, then increase to a steady state." A slower observer
  (`OBS_RADIUS` ≈ 0.98) then sets the sustained level, and the threshold sits below it.
  `BW`, `OBS_RADIUS`, and `THRESHOLD` are the three knobs at the top of `run_experiments.m`.
- The SDP/LMI of Eq. 34–35 (error-dynamics stability certificate) is also implemented in
  `design_uio.m` (`design_uio(..., 'sdp')`).

## Run

In MATLAB (developed on **R2023b**), from the repository folder:

```matlab
selftests          % per-module verifications (prints ID accuracy + UIO checks)
run_experiments    % -> figures/fig_*.png  (the four scenarios)
```

**Requirements:** MATLAB with the **Control System Toolbox** (`place`, `c2d`, `ss`).
The SDP/LMI gain path (`design_uio(..., 'sdp')`) additionally needs
[YALMIP](https://yalmip.github.io/) + a semidefinite solver (e.g. MOSEK); the headline
figures use pole placement and need neither.

## Note

Independent reproduction for educational / portfolio purposes. All credit for the method
belongs to the original authors; this repository implements the published method only and
redistributes none of the paper's text or figures.
