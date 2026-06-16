"""
Data-driven model identification (Section II-B of the paper, Willems' fundamental
lemma + least squares).

Using only input/output samples collected offline under a persistently-exciting input,
each DGU's discrete model is recovered with NO knowledge of R, L, C or the controller:

    [B_d | A_d] = X_{1,T} . [U_{0,T} ; X_{0,T}]^+        (Eq. 8, 10)
    C_d         = Y_{0,T} . X_{0,T}^+   ( = I, since y = x )   (Eq. 9, 56)

Assumption 1 needs T >= m(n+t)+n+t-1 = 11 samples for this 3-state, 2-input DGU.
"""
import numpy as np
from scipy.signal import cont2discrete
from params import DGU, TOB, VREF, LOAD_NOM
from dgu import primary_gains, dgu_ct


def dgu_continuous(i):
    p = DGU[i]
    Kg = primary_gains(p["R"], p["L"], p["C"])
    return dgu_ct(p["R"], p["L"], p["C"], Kg)


def _rk4_step(A, B, x, u, dt):
    k1 = A @ x + B @ u
    k2 = A @ (x + dt / 2 * k1) + B @ u
    k3 = A @ (x + dt / 2 * k2) + B @ u
    k4 = A @ (x + dt * k3) + B @ u
    return x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def collect_data(i, T=200, dt=TOB, seed=0, sigma_u=(2.0, 5.0)):
    """Offline experiment on DGU i: random (persistently-exciting) ZOH inputs about the
    operating point, random initial state. Returns U0T (m,T), X0T (n,T), X1T (n,T)."""
    rng = np.random.default_rng(seed)
    A, B, _ = dgu_continuous(i)
    n, m = 3, 2
    x = np.array([VREF, LOAD_NOM, 0.0]) + rng.normal(0, [5.0, 2.0, 0.02])
    U = np.zeros((m, T))
    X = np.zeros((n, T + 1))
    X[:, 0] = x
    for k in range(T):
        u = np.array([LOAD_NOM, VREF]) + rng.normal(0, sigma_u)
        U[:, k] = u
        x = _rk4_step(A, B, x, u, dt)
        X[:, k + 1] = x
    return U, X[:, :T], X[:, 1:T + 1]


def identify(U0T, X0T, X1T):
    """Data-based model matrices (Ad, Bd, Cd) from I/O data only."""
    m = U0T.shape[0]
    Theta = X1T @ np.linalg.pinv(np.vstack([U0T, X0T]))   # [Bd | Ad]
    Bd, Ad = Theta[:, :m], Theta[:, m:]
    Cd = X0T @ np.linalg.pinv(X0T)                        # = I (y = x)
    return Ad, Bd, Cd


def identify_dgu(i, T=200, dt=TOB, seed=0):
    return identify(*collect_data(i, T=T, dt=dt, seed=seed))


if __name__ == "__main__":
    print("Data-driven identification vs exact ZOH model (no parameters used)\n")
    for i in DGU:
        A, B, C = dgu_continuous(i)
        Ad_t, Bd_t, *_ = cont2discrete((A, B, C, 0), TOB, method="zoh")
        for T in (200, 11):
            Ad, Bd, Cd = identify_dgu(i, T=T)
            eA = np.abs(Ad - Ad_t).max()
            eB = np.abs(Bd - Bd_t).max()
            tag = "min-sample" if T == 11 else "          "
            print(f"  DGU{i} T={T:3d} {tag}: max|Ad-Ad_zoh|={eA:.2e}  "
                  f"max|Bd-Bd_zoh|={eB:.2e}  |eig Ad|max={np.abs(np.linalg.eigvals(Ad)).max():.4f}")
    print("\n(small errors => the data-based model reproduces the true dynamics)")
