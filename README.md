# Data-Driven Unknown Input Observers for FDIA Detection in DC Microgrids

A from-scratch reproduction of the data-driven attack-detection method in:

> G. Yang, L. Herrera, X. Yao, **"False Data Injection Attack Detection in DC Microgrids
> Based on Data-Driven Unknown Input Observers,"** *IEEE J. Emerg. Sel. Topics Power
> Electron.*, vol. 13, no. 3, pp. 3803–3816, Jun. 2025. doi:10.1109/JESTPE.2025.3539958

A bank of **unknown input observers (UIOs), built from input/output data alone — with no
knowledge of the line, converter, or controller parameters** — detects and *localizes*
false-data-injection (FDIA) attacks on the communication links of a four-DGU DC microgrid.
Reproduces the paper's simulation study (Section IV) end-to-end in pure Python.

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

| Module | Contents |
|---|---|
| `params.py` | Table I electrical parameters; ring topology; 8 communication links |
| `dgu.py` | Per-DGU 3-state model (Eq. 1–3); primary state-feedback by pole placement |
| `microgrid.py` | 4-DGU interconnection (R-L tie-lines) + droop primary + consensus secondary control (Eq. 12–16); RK4 simulation |
| `identification.py` | Data-based model `[B\|A]=X₁ₜ·[U₀ₜ;X₀ₜ]⁺`, `C=Y₀ₜ·X₀ₜ⁺` via Willems' lemma (Eq. 8–10) |
| `uio.py` | UIO design (Algorithm 1): input decoupling `H`, `A*`, gain `K₁` by pole placement **or** the SDP/LMI of Eq. 34–35 (cvxpy); residual generator |
| `run_experiments.py` | The four attack scenarios + figures |

**Pipeline:** simulate the microgrid → collect excited I/O data per DGU → identify each
data-based model → design one UIO per link → feed each UIO its received measurement →
flag any link whose residual ‖r‖² crosses the threshold.

## Reproduced results

Eight UIOs monitor the network; detection threshold on ‖r‖² is **0.05**.

| Scenario | Attacked link ‖r‖² | All other links | Figure |
|---|---|---|---|
| Load changes, **no attack** | — (max over *all* links = **1.3·10⁻⁹**) | below threshold | `fig_loadchange.png` |
| Constant FDIA on (2,1) | **0.42** (peak 1.05) | ~10⁻²⁶ | `fig_fdia_21.png` |
| Sequential FDIA on (3,4) then (3,2) | **0.73**, **3.20** | ~10⁻²⁶ | `fig_fdia_multi.png` |
| Time-varying FDIA on (2,1) | **1.56** | ~10⁻²⁶ | `fig_fdia_timevarying.png` |

Key reproduced claims:
- **Localization** — under an FDIA on link (j,i), *only* that UIO's residual rises; the
  other seven stay at ~10⁻²⁶. Sequential attacks are localized without conflict.
- **No false alarms** — three load steps move the operating point but leave every residual
  at ~10⁻⁹ (the unknown-input decoupling works).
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
- The SDP (Eq. 34–35) certifies error-dynamics stability via an LMI; the headline figures
  use pole placement at radius ≈0.9 for a clearly sustained, easily-thresholded residual.
  Both designs are in `uio.py`.

## Run

```bash
pip install -r requirements.txt
python run_experiments.py          # -> figures/fig_*.png
```

Module self-tests (each prints a verification):

```bash
python dgu.py              # per-DGU stability + steady-state tracking
python identification.py   # data-based model vs exact ZOH model (incl. 11-sample case)
python uio.py              # UIO stability + residual: blind to load, sharp to FDIA
```

## Note

Independent reproduction for educational / portfolio purposes. All credit for the method
belongs to the original authors; this repository implements the published method only and
redistributes none of the paper's text or figures.
