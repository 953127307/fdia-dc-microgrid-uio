"""
Physical parameters of the four-DGU DC microgrid and its ring network topology,
taken from Table I of:

    G. Yang, L. Herrera, X. Yao, "False Data Injection Attack Detection in DC
    Microgrids Based on Data-Driven Unknown Input Observers," IEEE J. Emerg. Sel.
    Topics Power Electron., vol. 13, no. 3, pp. 3803-3816, June 2025.

This is an independent reproduction for educational/portfolio purposes. SI units.
"""

VREF = 200.0      # global reference voltage [V]
LOAD_NOM = 3.0    # nominal load current at each DGU [A]
TS = 5e-6         # plant integration step [s]
TOB = 20e-6       # observer / data-sampling step [s]

# Per-DGU electrical parameters (Table I): R [ohm], L [H], C [F], droop gain [ohm]
DGU = {
    1: dict(R=10e-3, L=5e-3, C=200e-6, droop=0.4),
    2: dict(R=15e-3, L=6e-3, C=300e-6, droop=0.5),
    3: dict(R=20e-3, L=8e-3, C=400e-6, droop=0.6),
    4: dict(R=25e-3, L=9e-3, C=500e-6, droop=0.7),
}

# Physical tie-lines (Table I): undirected edge (i,j) -> R [ohm], L [H].
# Topology is a ring: 1 - 2 - 3 - 4 - 1.
LINES = {
    (1, 2): dict(R=1e-3, L=0.01e-3),
    (2, 3): dict(R=5e-3, L=0.05e-3),
    (3, 4): dict(R=6e-3, L=0.06e-3),
    (1, 4): dict(R=4e-3, L=0.05e-3),
}

# Communication neighbours (undirected ring).
NEIGHBORS = {1: [2, 4], 2: [1, 3], 3: [2, 4], 4: [3, 1]}

# Eight directed communication links (j -> i): DGU j transmits its (V, It, nu) to
# DGU i. UIO_(j,i) sits at DGU i and tracks DGU j from the received measurement.
COMM_LINKS = [(2, 1), (4, 1), (1, 2), (3, 2), (2, 3), (4, 3), (3, 4), (1, 4)]

N_STATE = 3       # per-DGU states: [V (node voltage), It (inductor current), nu (integrator)]
