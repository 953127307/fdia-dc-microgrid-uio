"""
FDIA detection / localization experiments on the four-DGU microgrid (Section IV).

A bank of eight data-driven UIOs (one per communication link) monitors the network.
For link (j,i) the UIO uses ONLY DGU j's data-based model and the measurement DGU i
receives from j. Under an FDIA on link (j,i), only that UIO's residual ||r||^2 crosses
the detection threshold -> the attack is detected and localized.
"""
import numpy as np
from params import COMM_LINKS, VREF, TOB
from identification import identify_dgu
from uio import design_uio, residual_normsq
from microgrid import simulate, steady_state, load_step


def design_all_uios():
    """One UIO per communication link, from the transmitting DGU's data-based model."""
    models = {j: identify_dgu(j, T=200) for j in (1, 2, 3, 4)}
    return {(j, i): design_uio(*models[j]) for (j, i) in COMM_LINKS}


def residuals_for(uios, comm):
    return {lnk: residual_normsq(uios[lnk], comm[lnk]) for lnk in COMM_LINKS}


def const_fdia(link, t_on, phi):
    phi = np.asarray(phi, float)
    def attacks(t):
        return {link: phi} if t >= t_on else {}
    return attacks


def merge_attacks(*specs):
    """Combine several (link, t_on, phi) constant attacks into one attacks(t)."""
    def attacks(t):
        out = {}
        for link, t_on, phi in specs:
            if t >= t_on:
                out[link] = np.asarray(phi, float)
        return out
    return attacks


def timevarying_fdia(link, t_on, mean=10.0, var=2.0, dt=TOB, n=200000, seed=1):
    """[0, alpha, 0] FDIA with alpha ~ N(mean, var), precomputed per step (reproducible)."""
    rng = np.random.default_rng(seed)
    alpha = mean + np.sqrt(var) * rng.standard_normal(n)
    def attacks(t):
        if t < t_on:
            return {}
        k = min(int(t / dt), n - 1)
        return {link: np.array([0.0, alpha[k], 0.0])}
    return attacks


THRESHOLD = 0.05      # detection threshold on ||r||^2 (nominal ~1e-26, attack ~0.4)


def plot_scenario(out, res, attacked, vlines, title, fname):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import os
    t = out["t"]
    fig, ax = plt.subplots(3, 1, figsize=(8.6, 8.2), sharex=True)
    for i in range(4):
        ax[0].plot(t, out["V"][:, i], lw=1.0, label=f"DGU{i+1}")
        ax[1].plot(t, out["It"][:, i], lw=1.0, label=f"DGU{i+1}")
    ax[0].axhline(VREF, ls="--", c="k", lw=.5)
    ax[0].set_ylabel("node voltage [V]")
    ax[1].set_ylabel("inductor current [A]")
    first_other = True
    for lnk in COMM_LINKS:
        if lnk in attacked:
            ax[2].plot(t, res[lnk], lw=1.9, zorder=3, label=f"UIO {lnk} (attacked)")
        else:
            ax[2].plot(t, res[lnk], lw=.7, color="0.72", zorder=1,
                       label="other UIOs" if first_other else None)
            first_other = False
    ax[2].axhline(THRESHOLD, ls="--", c="r", lw=.9, label=f"threshold = {THRESHOLD}")
    ax[2].set_ylabel(r"residual  $\|r_{(j,i)}\|^2$")
    ax[2].set_xlabel("time [s]")
    for tt in vlines:
        for a in ax:
            a.axvline(tt, ls=":", c="purple", lw=.9)
    ax[0].legend(ncol=4, fontsize=8, loc="best")
    ax[2].legend(fontsize=8, loc="upper left")
    for a in ax:
        a.grid(alpha=.3)
    ax[0].set_title(title)
    fig.tight_layout()
    os.makedirs("figures", exist_ok=True)
    fig.savefig(f"figures/{fname}", dpi=140)
    plt.close(fig)
    print("  saved figures/" + fname)


def _report(res, attacked, t_att):
    nom = slice(0, int((t_att - 0.02) / TOB))
    att = slice(int((t_att + 0.05) / TOB), None)
    for lnk in COMM_LINKS:
        tag = "  <== attacked" if lnk in attacked else ""
        print(f"    link {lnk}: nominal max={res[lnk][nom].max():.1e}  "
              f"attack max={res[lnk][att].max():.3f}{tag}")


if __name__ == "__main__":
    uios = design_all_uios()
    s_ss = steady_state()

    # ---- Scenario 1 (cf. Fig. 4): nominal + load changes -> residuals stay flat ----
    print("Scenario 1: load changes (no attack)")
    sched = [(0.6, 1, 2.0), (1.0, 2, 2.0), (1.4, 3, 2.0)]
    out, comm, _ = simulate(T=2.0, loads=load_step(sched), s0=s_ss)
    res = residuals_for(uios, comm)
    print(f"    max residual over ALL links/time = {max(r.max() for r in res.values()):.2e} "
          f"(<< {THRESHOLD}: load changes raise no alarm)")
    plot_scenario(out, res, attacked=[], vlines=[0.6, 1.0, 1.4],
                  title="Load changes, no attack — all residuals stay below threshold",
                  fname="fig_loadchange.png")

    # ---- Scenario 2 (cf. Fig. 5): constant FDIA [0,10,0] on link (2,1) at t=1.0 ----
    print("Scenario 2: constant FDIA on link (2,1) at t=1.0 s")
    out, comm, _ = simulate(T=2.0, attacks=const_fdia((2, 1), 1.0, [0, 10, 0]), s0=s_ss)
    res = residuals_for(uios, comm)
    _report(res, [(2, 1)], 1.0)
    plot_scenario(out, res, attacked=[(2, 1)], vlines=[1.0],
                  title="Constant FDIA on link (2,1) — detected and localized",
                  fname="fig_fdia_21.png")

    # ---- Scenario 3 (cf. Fig. 6): FDIAs on (3,4) at 0.7 s and (3,2) at 1.2 s ----
    print("Scenario 3: sequential FDIAs on (3,4) and (3,2)")
    atk = merge_attacks(((3, 4), 0.7, [0, 10, 0]), ((3, 2), 1.2, [0, 10, 0]))
    out, comm, _ = simulate(T=2.0, attacks=atk, s0=s_ss)
    res = residuals_for(uios, comm)
    _report(res, [(3, 4), (3, 2)], 0.7)
    plot_scenario(out, res, attacked=[(3, 4), (3, 2)], vlines=[0.7, 1.2],
                  title="Sequential FDIAs on (3,4) then (3,2) — each localized, no conflict",
                  fname="fig_fdia_multi.png")

    # ---- Scenario 4 (cf. Fig. 7): time-varying FDIA on (2,1) ----
    print("Scenario 4: time-varying FDIA on link (2,1) at t=1.0 s")
    out, comm, _ = simulate(T=2.0, attacks=timevarying_fdia((2, 1), 1.0), s0=s_ss)
    res = residuals_for(uios, comm)
    _report(res, [(2, 1)], 1.0)
    plot_scenario(out, res, attacked=[(2, 1)], vlines=[1.0],
                  title="Time-varying FDIA on link (2,1) — still detected and localized",
                  fname="fig_fdia_timevarying.png")

    print("done.")
