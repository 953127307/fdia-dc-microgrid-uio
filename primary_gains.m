function Kg = primary_gains(R, L, C, bw_factor, zeta)
% PRIMARY_GAINS  Design the primary state-feedback gains (k1,k2,k3) by pole placement.
%
% The primary converter law is u_conv = k1*V + k2*It + k3*nu.  We place the three
% closed-loop poles of the single-DGU loop at a well-damped 3rd-order response with
% bandwidth ~bw_factor/sqrt(LC).  The data-driven UIO never uses these gains; they
% only shape the plant that the identification then learns from data.
%
%   Kg = PRIMARY_GAINS(R,L,C)  uses bw_factor=2.0, zeta=0.6.

if nargin < 4 || isempty(bw_factor), bw_factor = 2.0; end
if nargin < 5 || isempty(zeta),      zeta      = 0.6; end

w0 = 1.0 / sqrt(L*C);
wc = bw_factor * w0;
poles = [ -wc;
          -zeta*wc + wc*sqrt(1 - zeta^2)*1i;
          -zeta*wc - wc*sqrt(1 - zeta^2)*1i ];

A_base = [ 0.0,      1.0/C,   0.0;
          -1.0/L,   -R/L,     0.0;
          -1.0,      0.0,     0.0 ];
b_g = [0.0; 1.0/L; 0.0];          % gains enter only the inductor-current row

K  = place(A_base, b_g, poles);   % eig(A_base - b_g*K) = poles
Kg = -K;                          % [k1 k2 k3] (row)
end
