function out = residual_normsq(des, Y, Xtrue)
% RESIDUAL_NORMSQ  Run a designed UIO over a received-measurement stream Y (steps x n)
% and return the detection residual ||r(k)||^2 per step (paper Eq. 27).
%
% UIO:  z(k+1) = F z(k) + K y(k),   x_hat(k) = z(k) + H y(k).
%
% Residual  r = C*e = C*(x - x_hat)   (Eq. 27).  In nominal operation this equals the
% computable output residual (I - C H) y - C z; under an attack the two differ by the
% instantaneous measurement feedthrough (I - C H)*phi.  The paper plots the
% estimation-error form (it ramps smoothly to steady state), so when the true
% transmitter state Xtrue is supplied we evaluate r against it:
%
%     r(k) = (I - C H) Xtrue(k) - C z(k),      z driven by the received y(k).
%
% With Xtrue omitted, the deployable measurement residual (I - C H) y - C z is returned
% (identical in nominal operation; adds a one-sample feedthrough transient under attack).

n  = size(des.F,1);
hasTruth = nargin >= 3 && ~isempty(Xtrue);
z  = (eye(n) - des.H*des.Cj) * Y(1,:)';      % reset from first measurement
out = zeros(size(Y,1),1);
for k = 1:size(Y,1)
    y = Y(k,:)';                              % received measurement drives the observer
    if hasTruth, s = Xtrue(k,:)'; else, s = y; end
    r = (eye(n) - des.Cj*des.H)*s - des.Cj*z;
    z = des.F*z + des.K*y;
    out(k) = r'*r;
end
end
