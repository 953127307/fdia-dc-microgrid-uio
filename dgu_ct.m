function [A, B, C] = dgu_ct(R, L, Ccap, Kg)
% DGU_CT  Continuous-time (A,B,C) for one DGU (Eq. 1-3) with the primary loop folded in.
%
% State  x = [V, It, nu]   (node voltage, inductor current, voltage-error integrator)
% Input  u = [Inet+IL, V*] (net current drawn at node = network+load, voltage reference)
% Output y = x             (Assumption 3: full state measured)
%
% The converter output voltage u_conv = k1*V + k2*It + k3*nu enters the inductor row,
% so that row of A carries (k1-1)/L, (k2-R)/L, k3/L.

k1 = Kg(1); k2 = Kg(2); k3 = Kg(3);

A = [ 0.0,         1.0/Ccap,     0.0;
     (k1-1)/L,    (k2-R)/L,      k3/L;
     -1.0,         0.0,          0.0 ];
B = [ -1.0/Ccap,  0.0;
       0.0,       0.0;
       0.0,       1.0 ];
C = eye(3);
end
