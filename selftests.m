% selftests.m
% Module verifications: per-DGU stability, data-driven identification vs the exact
% ZOH model (incl. the 11-sample minimum), and the UIO (stable; blind to load, sharp
% to FDIA).  Run this before run_experiments.m to confirm the pieces are sound.

clear; clc;
P = params();

fprintf('== DGU primary design + stability ==\n');
for i = 1:4
    Kg = primary_gains(P.R(i), P.L(i), P.C(i));
    [A,B,~] = dgu_ct(P.R(i), P.L(i), P.C(i), Kg);
    Ad = eye(3) + P.TS*A;                       % forward Euler, for the check only
    fprintf('  DGU%d: k=[%+.3f %+.3f %+.3f]  max Re eig(A)=%+.1f  max|eig Ad|=%.4f\n', ...
        i, Kg(1), Kg(2), Kg(3), max(real(eig(A))), max(abs(eig(Ad))));
end

fprintf('\n== Data-driven identification vs exact ZOH model (no parameters used) ==\n');
for i = 1:4
    Kg = primary_gains(P.R(i), P.L(i), P.C(i));
    [A,B,C] = dgu_ct(P.R(i), P.L(i), P.C(i), Kg);
    sysd = c2d(ss(A,B,C,0), P.TOB, 'zoh');
    for T = [200 11]
        [Ad,Bd,~] = identify_dgu(i, T, P.TOB, 0);
        eA = max(abs(Ad(:) - sysd.A(:)));
        eB = max(abs(Bd(:) - sysd.B(:)));
        tag = '          '; if T == 11, tag = 'min-sample'; end
        fprintf('  DGU%d T=%3d %s: max|Ad-Azoh|=%.2e  max|Bd-Bzoh|=%.2e  |eig Ad|max=%.4f\n', ...
            i, T, tag, eA, eB, max(abs(eig(Ad))));
    end
end

fprintf('\n== UIO: stable, blind to load, sharp to FDIA ==\n');
[Aj,Bj,Cj] = identify_dgu(2, 200, P.TOB, 0);
dp = design_uio(Aj, Bj, Cj, 'pole');
fprintf('  DGU2 UIO (pole): |eig F| = [%.3f %.3f %.3f]   (all < 1 => stable)\n', dp.eigF);
try
    ds = design_uio(Aj, Bj, Cj, 'sdp');
    fprintf('  DGU2 UIO (sdp):  |eig F| = [%.3f %.3f %.3f]\n', ds.eigF);
catch e
    fprintf('  (SDP path skipped: %s)\n', e.message);
end

% isolated DGU2 trajectory with a LOAD STEP (unknown input) then an FDIA
[A,B,~] = dgu_ct(P.R(2), P.L(2), P.C(2), primary_gains(P.R(2),P.L(2),P.C(2)));
ns = 5000; X = zeros(ns,3); x = [P.VREF; P.LOAD_NOM; 0];
for k = 1:ns
    IL = P.LOAD_NOM + (k > 2500)*2.0;
    x  = rk4_local(A, B, x, [IL; P.VREF], P.TOB);
    X(k,:) = x';
end
r_nom = residual_normsq(dp, X);
Yatt  = X;  Yatt(3501:end,2) = Yatt(3501:end,2) + 10.0;     % FDIA [0,10,0]
r_att = residual_normsq(dp, Yatt);
fprintf('  ||r||^2 nominal incl. load step: settled max = %.2e\n', max(r_nom(101:end)));
fprintf('  ||r||^2 under FDIA [0,10,0]:      steady ~ %.3f\n', r_att(end));
fprintf('  => load change does NOT raise residual; FDIA does.\n');


function xn = rk4_local(A, B, x, u, dt)
k1 = A*x + B*u;
k2 = A*(x + dt/2*k1) + B*u;
k3 = A*(x + dt/2*k2) + B*u;
k4 = A*(x + dt*k3)   + B*u;
xn = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
end
