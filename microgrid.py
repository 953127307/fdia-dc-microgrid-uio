"""
Four-DGU DC microgrid: physical R-L tie-lines (ring) + droop primary + consensus
secondary control (voltage averaging Eq.12-13, proportional current sharing Eq.14-16).

The averaged (non-switching) model is integrated with RK4 at 20 us. RK4 (not the
forward Euler the paper uses for its switching model) is needed here because the tiny
tie-line inductances form a lightly-damped ~kHz L-C resonance with the node capacitors;
RK4 is stable for that oscillatory mode at this step. All Table I parameters are kept.
We model the control-level averaged dynamics, not converter switching / OPAL-RT HIL.

Secondary-control PI gains and the coupling gain are NOT listed in the paper; the
values below were tuned to give clean voltage averaging and current sharing.
"""
import numpy as np
from params import DGU, LINES, NEIGHBORS, COMM_LINKS, VREF, LOAD_NOM, TOB
from dgu import primary_gains, dgu_ct

# ---- secondary-control gains (tuned; not given in the paper) ----
KP1, KI1 = 1.0, 80.0      # voltage regulator PI
KP2, KI2 = 1.5, 40.0      # current regulator PI
CGAIN = 1.0               # current-sharing coupling gain c

# ---- precompute per-DGU continuous matrices (primary loop folded in) ----
_A = np.zeros((4, 3, 3))
_B = np.zeros((4, 3, 2))
for _i, _p in DGU.items():
    _Kg = primary_gains(_p["R"], _p["L"], _p["C"])
    _Amat, _Bmat, _ = dgu_ct(_p["R"], _p["L"], _p["C"], _Kg)
    _A[_i - 1], _B[_i - 1] = _Amat, _Bmat
_DROOP = np.array([DGU[i]["droop"] for i in (1, 2, 3, 4)])

# ---- graph + network incidence ----
_ADJ = np.array([[0, 1, 0, 1],
                 [1, 0, 1, 0],
                 [0, 1, 0, 1],
                 [1, 0, 1, 0]], float)           # ring 1-2-3-4-1
_LAP = np.diag(_ADJ.sum(1)) - _ADJ               # graph Laplacian
_LINE_KEYS = list(LINES.keys())                  # [(1,2),(2,3),(3,4),(1,4)]
_M = np.zeros((4, 4))                             # node x line incidence (+leave/-enter)
for _li, (_a, _b) in enumerate(_LINE_KEYS):
    _M[_a - 1, _li], _M[_b - 1, _li] = 1.0, -1.0
_RL = np.array([LINES[k]["R"] for k in _LINE_KEYS])
_LL = np.array([LINES[k]["L"] for k in _LINE_KEYS])


def _attack_contrib(att):
    cV, cIt = np.zeros(4), np.zeros(4)
    for (j, i), phi in att.items():
        cV[i - 1] += phi[0]
        cIt[i - 1] += phi[1]
    return cV, cIt


def _deriv(t, s, loads, attacks):
    Xd = s[0:12].reshape(4, 3)
    Il = s[12:16]
    Sec = s[16:28].reshape(4, 3)
    V, It = Xd[:, 0], Xd[:, 1]
    sig, xi, chi = Sec[:, 0], Sec[:, 1], Sec[:, 2]

    IL = np.full(4, LOAD_NOM) if loads is None else np.asarray(loads(t), float)
    att = {} if attacks is None else (attacks(t) or {})
    cV, cIt = _attack_contrib(att)

    Vbar = V + sig
    dsig = -(_LAP @ V) + cV
    eV = VREF - Vbar
    dV1 = KP1 * eV + KI1 * xi
    Iavg = CGAIN * (-(_LAP @ It) + cIt)
    dV2 = KP2 * Iavg + KI2 * chi
    Vstar = dV1 + dV2 + VREF - It * _DROOP

    Inet = _M @ Il
    u = np.stack([Inet + IL, Vstar], axis=1)
    dXd = np.einsum("nij,nj->ni", _A, Xd) + np.einsum("nij,nj->ni", _B, u)
    dIl = (_M.T @ V - _RL * Il) / _LL

    ds = np.empty(28)
    ds[0:12] = dXd.ravel()
    ds[12:16] = dIl
    ds[16:28] = np.stack([dsig, eV, Iavg], axis=1).ravel()
    return ds


def simulate(T=2.0, loads=None, attacks=None, dt=TOB, s0=None):
    """RK4 simulation. Returns (out, comm, s_final).
    out: t, V[,4], It[,4], nu[,4], IL[,4].  comm: {(j,i): array[,3]} received measurements.
    s0/s_final let scenarios warm-start from a settled steady state."""
    n = int(T / dt)
    s = np.zeros(28) if s0 is None else s0.copy()
    out = {k: np.zeros((n, 4)) for k in ("V", "It", "nu", "IL")}
    out["t"] = np.arange(n) * dt
    comm = {lnk: np.zeros((n, 3)) for lnk in COMM_LINKS}

    for k in range(n):
        t = k * dt
        Xd = s[0:12].reshape(4, 3)
        out["V"][k], out["It"][k], out["nu"][k] = Xd[:, 0], Xd[:, 1], Xd[:, 2]
        IL = np.full(4, LOAD_NOM) if loads is None else np.asarray(loads(t), float)
        out["IL"][k] = IL
        att = {} if attacks is None else (attacks(t) or {})
        for (j, i) in COMM_LINKS:
            y = Xd[j - 1].copy()
            if (j, i) in att:
                y = y + att[(j, i)]
            comm[(j, i)][k] = y

        k1 = _deriv(t, s, loads, attacks)
        k2 = _deriv(t + dt / 2, s + dt / 2 * k1, loads, attacks)
        k3 = _deriv(t + dt / 2, s + dt / 2 * k2, loads, attacks)
        k4 = _deriv(t + dt, s + dt * k3, loads, attacks)
        s = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return out, comm, s


def steady_state(T=0.6, dt=TOB):
    """Run nominal operation to a settled state and return the final state vector."""
    _, _, s = simulate(T=T, dt=dt)
    return s


def load_step(schedule):
    """loads(t) callable. schedule: list of (t_on, dgu_index, delta_amps)."""
    def loads(t):
        IL = np.full(4, LOAD_NOM)
        for t_on, i, d in schedule:
            if t >= t_on:
                IL[i - 1] += d
        return IL
    return loads


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import os

    s_ss = steady_state()
    sched = [(0.6, 1, 2.0), (1.0, 2, 2.0), (1.4, 3, 2.0)]
    out, comm, _ = simulate(T=2.0, loads=load_step(sched), s0=s_ss)

    print("steady-state (end of run):")
    for i in range(4):
        print(f"  DGU{i+1}: V={out['V'][-1,i]:7.3f} V   It={out['It'][-1,i]:6.3f} A")
    print("max |V| over run:", np.nanmax(np.abs(out["V"])))

    fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    for i in range(4):
        ax[0].plot(out["t"], out["V"][:, i], label=f"DGU{i+1}")
        ax[1].plot(out["t"], out["It"][:, i], label=f"DGU{i+1}")
    ax[0].set_ylabel("node voltage [V]"); ax[0].axhline(VREF, ls="--", c="k", lw=.6)
    ax[1].set_ylabel("inductor current [A]"); ax[1].set_xlabel("time [s]")
    ax[0].legend(ncol=4, fontsize=8); ax[0].grid(alpha=.3); ax[1].grid(alpha=.3)
    ax[0].set_title("Nominal operation with load changes")
    os.makedirs("figures", exist_ok=True)
    fig.tight_layout(); fig.savefig("figures/_check_nominal.png", dpi=130)
    print("saved figures/_check_nominal.png")
