function [out, comm, sfin, truth] = simulate_microgrid(M, T, loadSched, attackSpecs, dt, s0)
% SIMULATE_MICROGRID  RK4 simulation of the averaged 4-DGU DC-microgrid control model.
%
%   M           model struct from microgrid_model()
%   T           horizon [s]
%   loadSched   struct array (t_on, dgu, delta) of load steps,  [] = nominal load
%   attackSpecs struct array (link=[j i], t_on, phi[1x3], tv, alpha),  [] = no attack
%   dt          step [s]                 (default M.P.TOB)
%   s0          warm-start state (28x1)  (default zeros)
%
% State layout (28): [DGU 1..4 of (V,It,nu)] [4 tie-line currents] [DGU 1..4 of (sig,xi,chi)].
% RK4 (not the paper's forward Euler) is used because the sub-mH tie-lines form a
% lightly-damped ~kHz L-C resonance with the node capacitors; RK4 is stable for it at
% this step.  The data-based identification recovers the true sampled model regardless.
%
% Returns:  out  (t,V,It,nu,IL each n x 4),  comm (1 x nLink cell of received y, n x 3),
%           sfin (final state, for warm-starting).

P = M.P;
if nargin < 5 || isempty(dt), dt = P.TOB; end
if nargin < 6 || isempty(s0), s0 = zeros(28,1); end
n  = floor(T/dt);
s  = s0(:);
nL = size(M.COMM_LINKS,1);

out.t  = (0:n-1)' * dt;
out.V  = zeros(n,4); out.It = zeros(n,4); out.nu = zeros(n,4); out.IL = zeros(n,4);
comm  = cell(1,nL);                 % received (possibly corrupted) measurement
truth = cell(1,nL);                 % true transmitter state (for the estimation-error residual)
for li = 1:nL, comm{li} = zeros(n,3); truth{li} = zeros(n,3); end

for k = 1:n
    t  = (k-1)*dt;
    Xd = reshape(s(1:12),3,4)';            % 4x3 [V It nu] per DGU
    out.V(k,:)  = Xd(:,1)';
    out.It(k,:) = Xd(:,2)';
    out.nu(k,:) = Xd(:,3)';
    out.IL(k,:) = load_current(P.LOAD_NOM, loadSched, t)';

    % sampled (possibly corrupted) measurement on each communication link
    [aL, aPhi] = active_attacks(attackSpecs, t, dt);
    for li = 1:nL
        j = M.COMM_LINKS(li,1); i = M.COMM_LINKS(li,2);
        y = Xd(j,:)';
        truth{li}(k,:) = y';              % true state DGU j transmits (uncorrupted)
        q = find(aL(:,1)==j & aL(:,2)==i, 1);
        if ~isempty(q), y = y + aPhi(q,:)'; end
        comm{li}(k,:) = y';
    end

    f1 = deriv(M, t,      s,          loadSched, attackSpecs, dt);
    f2 = deriv(M, t+dt/2, s+dt/2*f1,  loadSched, attackSpecs, dt);
    f3 = deriv(M, t+dt/2, s+dt/2*f2,  loadSched, attackSpecs, dt);
    f4 = deriv(M, t+dt,   s+dt*f3,    loadSched, attackSpecs, dt);
    s  = s + dt/6*(f1 + 2*f2 + 2*f3 + f4);
end
sfin = s;
end


function ds = deriv(M, t, s, loadSched, attackSpecs, dt)
P   = M.P;
Xd  = reshape(s(1:12),3,4)';
Il  = s(13:16);
Sec = reshape(s(17:28),3,4)';
V = Xd(:,1); It = Xd(:,2);
sig = Sec(:,1); xi = Sec(:,2); chi = Sec(:,3);

IL = load_current(P.LOAD_NOM, loadSched, t);
[aL, aPhi] = active_attacks(attackSpecs, t, dt);
cV = zeros(4,1); cIt = zeros(4,1);          % attack corrupts the consensus of DGU i
for q = 1:size(aL,1)
    i = aL(q,2);
    cV(i)  = cV(i)  + aPhi(q,1);
    cIt(i) = cIt(i) + aPhi(q,2);
end

Vbar  = V + sig;
dsig  = -(M.LAP*V) + cV;
eV    = P.VREF - Vbar;
dV1   = M.KP1*eV + M.KI1*xi;
Iavg  = M.CGAIN*(-(M.LAP*It) + cIt);
dV2   = M.KP2*Iavg + M.KI2*chi;
Vstar = dV1 + dV2 + P.VREF - It.*M.droop;

Inet = M.Minc*Il;
u    = [Inet+IL, Vstar];                    % 4x2  [Inet+IL, V*]
dXd  = zeros(4,3);
for ii = 1:4
    dXd(ii,:) = (M.A(:,:,ii)*Xd(ii,:)' + M.B(:,:,ii)*u(ii,:)')';
end
dIl  = (M.Minc'*V - M.RL.*Il) ./ M.LL;
dSec = [dsig, eV, Iavg];                     % d(sig)= -L V + cV, d(xi)=eV, d(chi)=Iavg

ds = zeros(28,1);
ds(1:12)  = reshape(dXd',12,1);
ds(13:16) = dIl;
ds(17:28) = reshape(dSec',12,1);
end


function IL = load_current(nom, loadSched, t)
IL = nom*ones(4,1);
if ~isempty(loadSched)
    for q = 1:numel(loadSched)
        if t >= loadSched(q).t_on
            IL(loadSched(q).dgu) = IL(loadSched(q).dgu) + loadSched(q).delta;
        end
    end
end
end


function [links, phis] = active_attacks(attackSpecs, t, dt)
links = zeros(0,2); phis = zeros(0,3);
if isempty(attackSpecs), return; end
for q = 1:numel(attackSpecs)
    a = attackSpecs(q);
    if t < a.t_on, continue; end
    if isfield(a,'tv') && a.tv
        kk  = min(floor(t/dt)+1, numel(a.alpha));
        phi = [0, a.alpha(kk), 0];
    else
        phi = a.phi;
    end
    links(end+1,:) = a.link;  %#ok<AGROW>
    phis(end+1,:)  = phi;     %#ok<AGROW>
end
end
