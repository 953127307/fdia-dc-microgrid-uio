"""
Data-driven Unknown Input Observer (Section III-B/C, Algorithm 1).

For communication link (j -> i), using ONLY the data-based model (A_j, B_j, C_j) of the
transmitting DGU j, build a UIO that
  * decouples all of DGU j's inputs u_j (loads, neighbour currents) from the error
    dynamics -> residual stays ~0 under load/operating-point changes (no false alarm), and
  * makes the residual r_(j,i) = C_j e spike when the received measurement y_(j,i) is
    corrupted by an FDIA on that link -> detection + localization.

Algorithm 1:
  existence : rank(C_j B_j) = rank(B_j)
  H         = B_j (C_j B_j)^+                      so (I - H C_j) B_j = 0
  A*        = (I - H C_j) A_j
  K1        : F = A* - K1 C_j Schur  (pole placement OR the SDP of Eq. 34-35)
  K2 = F H ,  K = K1 + K2
UIO:  z(k+1) = F z(k) + K y(k),  x_hat = z + H y,  r = (I - C_j H) y - C_j z.
"""
import numpy as np
import cvxpy as cp
from numpy.linalg import matrix_rank, inv, eigvals


def _sdp_K1(Astar, Cj, decay):
    """Solve Eq.(34)-(35): find P>0, Q=P K1 with F=A*-K1 Cj Schur (|eig|<decay).
    Returns K1 = P^{-1} Q."""
    n = Astar.shape[0]
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n))
    # [[decay^2 P, A*^T P - Cj^T Q^T], [P A* - Q Cj, P]] >> 0  <=>  F^T P F - decay^2 P < 0
    M = cp.bmat([[decay**2 * P, Astar.T @ P - Cj.T @ Q.T],
                 [P @ Astar - Q @ Cj, P]])
    cons = [P >> np.eye(n), M >> 1e-9 * np.eye(2 * n)]
    cp.Problem(cp.Minimize(cp.trace(P)), cons).solve(solver=cp.SCS, eps=1e-9)
    if P.value is None:
        raise RuntimeError("SDP infeasible")
    return np.linalg.solve(P.value, Q.value)


def design_uio(Aj, Bj, Cj, method="pole", decay=0.8, place=(0.90, 0.86, 0.82)):
    n = Aj.shape[0]
    CB = Cj @ Bj
    if matrix_rank(CB, tol=1e-6) != matrix_rank(Bj, tol=1e-6):
        raise ValueError("UIO existence condition rank(Cj Bj)=rank(Bj) failed")
    H = Bj @ inv(CB.T @ CB) @ CB.T                 # (I - H Cj) Bj = 0
    Astar = (np.eye(n) - H @ Cj) @ Aj
    if method == "pole":
        from scipy.signal import place_poles
        K1 = place_poles(Astar.T, Cj.T, np.array(place)).gain_matrix.T
    else:
        K1 = _sdp_K1(Astar, Cj, decay)
    F = Astar - K1 @ Cj
    K = K1 + F @ H                                  # K = K1 + K2,  K2 = F H
    return dict(F=F, K=K, H=H, Cj=Cj, eigF=np.sort(np.abs(eigvals(F)))[::-1])


class UIO:
    """Runs a designed UIO over a stream of received measurements y(k)."""
    def __init__(self, des):
        self.F, self.K, self.H, self.Cj = des["F"], des["K"], des["H"], des["Cj"]
        self.n = self.F.shape[0]
        self.z = np.zeros(self.n)

    def reset(self, y0):
        self.z = (np.eye(self.n) - self.H @ self.Cj) @ y0
        return self

    def step(self, y):
        r = (np.eye(self.n) - self.Cj @ self.H) @ y - self.Cj @ self.z
        self.z = self.F @ self.z + self.K @ y
        return r


def residual_normsq(des, Y):
    """||r(k)||^2 over a measurement array Y (steps, n)."""
    u = UIO(des).reset(Y[0])
    out = np.empty(len(Y))
    for k in range(len(Y)):
        r = u.step(Y[k])
        out[k] = r @ r
    return out


if __name__ == "__main__":
    from identification import identify_dgu, dgu_continuous, _rk4_step
    from params import TOB, VREF, LOAD_NOM

    # design a UIO from DGU 2's data-based model, via SDP and via pole placement
    Aj, Bj, Cj = identify_dgu(2, T=200)
    for m in ("sdp", "pole"):
        d = design_uio(Aj, Bj, Cj, method=m)
        print(f"  DGU2 UIO ({m}): |eig F| = {np.round(d['eigF'], 4)}  (all < 1 => stable)")

    des = design_uio(Aj, Bj, Cj, method="sdp")

    # isolated DGU2 trajectory with a LOAD STEP (unknown input) at 0.05 s
    A, B, _ = dgu_continuous(2)
    n_steps = 5000
    X = np.zeros((n_steps, 3))
    x = np.array([VREF, LOAD_NOM, 0.0])
    for k in range(n_steps):
        IL = LOAD_NOM + (2.0 if k > 2500 else 0.0)
        x = _rk4_step(A, B, x, np.array([IL, VREF]), TOB)
        X[k] = x
    r_nom = residual_normsq(des, X)

    # same trajectory but with an FDIA phi=[0,10,0] on the received current after k=3500
    Yatt = X.copy()
    Yatt[3500:, 1] += 10.0
    r_att = residual_normsq(des, Yatt)

    print(f"\n  residual ||r||^2 — nominal incl. load step: settled max = {r_nom[100:].max():.2e}")
    print(f"  residual ||r||^2 — under FDIA [0,10,0]:     steady ~ {r_att[-1]:.3f}")
    print("  => load change does NOT raise residual; FDIA does (decoupling + detection).")
