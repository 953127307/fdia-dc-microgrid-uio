function M = microgrid_model(bw)
% MICROGRID_MODEL  Precompute the 4-DGU interconnected model used by simulate_microgrid.
%   M = MICROGRID_MODEL(bw)  sets the primary-loop bandwidth factor (scalar, or a
%   4-vector for per-DGU tuning).  Higher bw -> faster primary loops -> more ZOH mixing
%   in the sampled model, which shrinks the UIO residual's attack feedthrough.
%
% Builds: per-DGU continuous (A,B) with the primary loop folded in, droop vector,
% communication-graph Laplacian, physical node-line incidence and tie-line R/L, and
% the (tuned) secondary-control gains.  Secondary PI gains and the coupling gain are
% NOT listed in the paper; the values below give clean voltage averaging / current
% sharing.  The data-driven UIO never uses any of this -- it only sees data.

if nargin < 1 || isempty(bw), bw = 2.0; end
P = params();
M.P = P;
M.bw = bw;

% per-DGU continuous matrices
M.A = zeros(3,3,4);
M.B = zeros(3,2,4);
for i = 1:4
    Kg = primary_gains(P.R(i), P.L(i), P.C(i), bw(min(i,numel(bw))));
    [A, B, ~] = dgu_ct(P.R(i), P.L(i), P.C(i), Kg);
    M.A(:,:,i) = A;
    M.B(:,:,i) = B;
end
M.droop = P.droop(:);                         % 4x1

% communication graph
M.LAP = diag(sum(P.ADJ,2)) - P.ADJ;           % graph Laplacian

% physical network incidence (node x line): +1 leaves a, -1 enters b
nl = size(P.LINES,1);
M.Minc = zeros(4, nl);
for li = 1:nl
    a = P.LINES(li,1); b = P.LINES(li,2);
    M.Minc(a,li) =  1.0;
    M.Minc(b,li) = -1.0;
end
M.RL = P.LINES(:,3);                          % tie-line resistances (nl x 1)
M.LL = P.LINES(:,4);                          % tie-line inductances (nl x 1)

% secondary-control gains (tuned; not given in the paper)
M.KP1 = 1.0;  M.KI1 = 80.0;                   % voltage-averaging PI
M.KP2 = 1.5;  M.KI2 = 40.0;                   % current-sharing PI
M.CGAIN = 1.0;                                % current-sharing coupling gain c

M.COMM_LINKS = P.COMM_LINKS;
end
