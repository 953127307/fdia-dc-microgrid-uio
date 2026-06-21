function P = params()
% PARAMS  Physical parameters of the four-DGU DC microgrid and its ring network.
%
% Table I of:
%   G. Yang, L. Herrera, X. Yao, "False Data Injection Attack Detection in DC
%   Microgrids Based on Data-Driven Unknown Input Observers," IEEE J. Emerg.
%   Sel. Topics Power Electron., vol. 13, no. 3, pp. 3803-3816, June 2025.
%
% Independent reproduction for educational/portfolio purposes. SI units.

P.VREF     = 200.0;     % global reference voltage [V]
P.LOAD_NOM = 3.0;       % nominal load current at each DGU [A]
P.TS       = 5e-6;      % plant integration step [s]
P.TOB      = 20e-6;     % observer / data-sampling step [s]
P.N_STATE  = 3;         % per-DGU states: [V (node voltage), It (inductor current), nu (integrator)]

% Per-DGU electrical parameters (Table I), indexed 1..4:  R [ohm], L [H], C [F], droop [ohm]
P.R     = [10e-3, 15e-3, 20e-3, 25e-3];
P.L     = [ 5e-3,  6e-3,  8e-3,  9e-3];
P.C     = [200e-6, 300e-6, 400e-6, 500e-6];
P.droop = [0.4, 0.5, 0.6, 0.7];

% Physical tie-lines (Table I), ring 1-2-3-4-1.  Each row: [a b R(ohm) L(H)].
P.LINES = [1 2 1e-3 0.01e-3;
           2 3 5e-3 0.05e-3;
           3 4 6e-3 0.06e-3;
           1 4 4e-3 0.05e-3];

% Eight directed communication links (j -> i): DGU j transmits its (V,It,nu) to DGU i.
% UIO_(j,i) sits at DGU i and tracks DGU j from the received measurement.
P.COMM_LINKS = [2 1; 4 1; 1 2; 3 2; 2 3; 4 3; 3 4; 1 4];

% Communication adjacency (undirected ring 1-2-3-4-1).
P.ADJ = [0 1 0 1;
         1 0 1 0;
         0 1 0 1;
         1 0 1 0];
end
