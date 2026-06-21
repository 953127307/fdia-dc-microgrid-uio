function des = design_uio(Aj, Bj, Cj, method, decay, placePoles)
% DESIGN_UIO  Data-driven Unknown Input Observer for one link (Section III-B/C, Algorithm 1).
%
% Using ONLY the data-based model (Aj,Bj,Cj) of the transmitting DGU j, build a UIO that
%   * decouples all of DGU j's inputs (loads, neighbour currents, V*) from the error
%     dynamics  -> residual stays ~0 under load/operating-point changes (no false alarm), and
%   * makes the residual spike when the received measurement is corrupted by an FDIA.
%
% Algorithm 1:
%   existence : rank(Cj*Bj) = rank(Bj)
%   H         = Bj*(Cj*Bj)^+                         so (I - H*Cj)*Bj = 0
%   A*        = (I - H*Cj)*Aj
%   K1        : F = A* - K1*Cj Schur  (pole placement OR the SDP of Eq. 34-35)
%   K2 = F*H ,  K = K1 + K2
%
%   des = DESIGN_UIO(Aj,Bj,Cj)                 pole placement at radius ~0.9 (default)
%   des = DESIGN_UIO(Aj,Bj,Cj,'sdp',decay)     LMI of Eq. 34-35 (needs YALMIP+MOSEK)

if nargin < 4 || isempty(method),     method = 'pole';            end
if nargin < 5 || isempty(decay),      decay  = 0.8;               end
if nargin < 6 || isempty(placePoles), placePoles = [0.80 0.76 0.72]; end

n  = size(Aj,1);
CB = Cj*Bj;
if rank(CB,1e-6) ~= rank(Bj,1e-6)
    error('UIO existence condition rank(Cj*Bj)=rank(Bj) failed');
end
H     = Bj * inv(CB'*CB) * CB';        % (I - H*Cj)*Bj = 0
Astar = (eye(n) - H*Cj) * Aj;

if strcmpi(method,'pole')
    K1 = place(Astar', Cj', placePoles)';   % eig(A* - K1*Cj) = placePoles
else
    K1 = sdp_K1(Astar, Cj, decay);
end
F = Astar - K1*Cj;
K = K1 + F*H;                           % K = K1 + K2,  K2 = F*H

des.F   = F;  des.K = K;  des.H = H;  des.Cj = Cj;
des.eigF = sort(abs(eig(F)), 'descend');
end


function K1 = sdp_K1(Astar, Cj, decay)
% Solve Eq.(34)-(35): find P>0, Q=P*K1 with F=A*-K1*Cj Schur (|eig F| < decay).
% [[decay^2 P, A*'P - Cj'Q'], [P A* - Q Cj, P]] >> 0  <=>  F' P F - decay^2 P < 0.
n = size(Astar,1);
P = sdpvar(n, n, 'symmetric');
Q = sdpvar(n, n, 'full');
Mlmi = [decay^2*P,        Astar'*P - Cj'*Q';
        P*Astar - Q*Cj,   P];
cons = [P >= eye(n), Mlmi >= 1e-9*eye(2*n)];
sol  = optimize(cons, trace(P), sdpsettings('solver','mosek','verbose',0));
if sol.problem ~= 0
    error('SDP failed: %s', sol.info);
end
K1 = value(P) \ value(Q);
end
