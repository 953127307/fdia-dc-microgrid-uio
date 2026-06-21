function [Ad, Bd, Cd] = identify_dgu(i, T, dt, seed, bw)
% IDENTIFY_DGU  Data-driven discrete model of DGU i from I/O data only (Section II-B).
%
% Willems' fundamental lemma + least squares.  Using only input/output samples
% collected offline under a persistently-exciting input, the discrete model is
% recovered with NO knowledge of R, L, C or the controller:
%
%     [Bd | Ad] = X1T * pinv([U0T ; X0T])        (Eq. 8, 10)
%     Cd        = Y0T * pinv(X0T)   ( = I )       (Eq. 9, 56)
%
% Assumption 1 needs T >= m(n+t)+n+t-1 = 11 samples for this 3-state, 2-input DGU.
%
%   [Ad,Bd,Cd] = IDENTIFY_DGU(i)  uses T=200, dt=TOB, seed=0.

P = params();
if nargin < 2 || isempty(T),    T = 200;     end
if nargin < 3 || isempty(dt),   dt = P.TOB;  end
if nargin < 4 || isempty(seed), seed = 0;    end
if nargin < 5 || isempty(bw),   bw = 2.0;    end

[U0T, X0T, X1T] = collect_data(i, T, dt, seed, P, bw);
[Ad, Bd, Cd]    = identify(U0T, X0T, X1T);
end


function [A, B, C] = dgu_continuous(i, P, bw)
Kg = primary_gains(P.R(i), P.L(i), P.C(i), bw(min(i,numel(bw))));
[A, B, C] = dgu_ct(P.R(i), P.L(i), P.C(i), Kg);
end


function [U0T, X0T, X1T] = collect_data(i, T, dt, seed, P, bw)
% Offline experiment on DGU i: random (persistently-exciting) ZOH inputs about the
% operating point, random initial state.  Returns U0T (m,T), X0T (n,T), X1T (n,T).
rng(seed, 'twister');
[A, B, ~] = dgu_continuous(i, P, bw);
n = 3; m = 2;
sigma_u = [2.0; 5.0];
x = [P.VREF; P.LOAD_NOM; 0.0] + randn(3,1).*[5.0; 2.0; 0.02];
U = zeros(m, T);
X = zeros(n, T+1);  X(:,1) = x;
for k = 1:T
    u = [P.LOAD_NOM; P.VREF] + randn(2,1).*sigma_u;
    U(:,k) = u;
    x = rk4_step(A, B, x, u, dt);
    X(:,k+1) = x;
end
U0T = U;  X0T = X(:,1:T);  X1T = X(:,2:T+1);
end


function xn = rk4_step(A, B, x, u, dt)
k1 = A*x + B*u;
k2 = A*(x + dt/2*k1) + B*u;
k3 = A*(x + dt/2*k2) + B*u;
k4 = A*(x + dt*k3)   + B*u;
xn = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
end


function [Ad, Bd, Cd] = identify(U0T, X0T, X1T)
m     = size(U0T,1);
Theta = X1T * pinv([U0T; X0T]);     % [Bd | Ad]
Bd    = Theta(:, 1:m);
Ad    = Theta(:, m+1:end);
Cd    = X0T * pinv(X0T);            % = I, since y = x
end
