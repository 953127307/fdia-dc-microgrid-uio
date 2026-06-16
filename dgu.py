"""
Single DGU dynamic model (Eq. 1-3 of the paper) and primary state-feedback design.

State  x = [V, It, nu]      (node voltage, inductor current, voltage-error integrator)
Input  u = [Inet+IL, V*]    (net current drawn at node = network+load, voltage reference)
Output y = x               (Assumption 3: full state measured)

Continuous model  xdot = A x + B u,  with the primary converter law folded in:
the converter output voltage is u_conv = k1 V + k2 It + k3 nu, so the inductor row
of A carries (k1-1)/L, (k2-R)/L, k3/L. The gains (k1,k2,k3) are designed here by
pole placement; the data-driven UIO never uses them (it identifies the model from data).
"""
import numpy as np
from scipy.signal import place_poles


def primary_gains(R, L, C, bw_factor=2.0, zeta=0.6):
    """Design (k1,k2,k3) so the primary loop has a well-damped 3rd-order response
    at bandwidth ~bw_factor * natural frequency 1/sqrt(LC)."""
    w0 = 1.0 / np.sqrt(L * C)
    wc = bw_factor * w0
    poles = np.array([
        -wc,
        -zeta * wc + wc * np.sqrt(1 - zeta**2) * 1j,
        -zeta * wc - wc * np.sqrt(1 - zeta**2) * 1j,
    ])
    A_base = np.array([[0.0, 1.0 / C, 0.0],
                       [-1.0 / L, -R / L, 0.0],
                       [-1.0, 0.0, 0.0]])
    b_g = np.array([[0.0], [1.0 / L], [0.0]])          # gains enter only the It row
    K = place_poles(A_base, b_g, poles).gain_matrix    # A_base - b_g K -> poles
    return (-K).flatten()                              # [k1, k2, k3]


def dgu_ct(R, L, C, Kg):
    """Continuous-time (A, B, C) for one DGU given primary gains Kg=[k1,k2,k3]."""
    k1, k2, k3 = Kg
    A = np.array([[0.0,        1.0 / C,     0.0],
                  [(k1 - 1) / L, (k2 - R) / L, k3 / L],
                  [-1.0,       0.0,         0.0]])
    B = np.array([[-1.0 / C, 0.0],
                  [0.0,      0.0],
                  [0.0,      1.0]])
    C = np.eye(3)
    return A, B, C


def forward_euler(A, B, Ts):
    """Forward-Euler discretization used by the paper: Ad = I + Ts A, Bd = Ts B."""
    n = A.shape[0]
    return np.eye(n) + Ts * A, Ts * B


if __name__ == "__main__":
    from params import DGU, TS, VREF, LOAD_NOM

    print("Per-DGU primary design and stability check")
    for i, p in DGU.items():
        Kg = primary_gains(p["R"], p["L"], p["C"])
        A, B, C = dgu_ct(p["R"], p["L"], p["C"], Kg)
        Ad, Bd = forward_euler(A, B, TS)
        ct = np.linalg.eigvals(A)
        dt = np.abs(np.linalg.eigvals(Ad))
        print(f"  DGU{i}: k=[{Kg[0]:+.3f},{Kg[1]:+.3f},{Kg[2]:+.3f}]  "
              f"max Re(eig A)={ct.real.max():+.1f}  max|eig Ad|={dt.max():.4f}")

    # Steady-state tracking check on DGU1: V should reach VREF, It the load current.
    p = DGU[1]
    Kg = primary_gains(p["R"], p["L"], p["C"])
    A, B, C = dgu_ct(p["R"], p["L"], p["C"], Kg)
    Ad, Bd = forward_euler(A, B, TS)
    x = np.zeros(3)
    u = np.array([LOAD_NOM, VREF])     # [Inet+IL, V*]
    for _ in range(200000):            # 1 s at 5 us
        x = Ad @ x + Bd @ u
    print(f"\n  DGU1 steady state: V={x[0]:.3f} V (target {VREF}),  "
          f"It={x[1]:.3f} A (target {LOAD_NOM}),  nu={x[2]:.4f}")
