function coeff = f16_aerodynamics(alpha, V, q, delta_e, p)
% F16_AERODYNAMICS Source-model aerodynamic coefficients.
%   Inputs: alpha [rad], V [m/s], q [rad/s], delta_e [rad], fixed p from
%   f16_parameters. Returns coeff = [CX; CZ; CM] (3-by-1).
%   Angles are converted to degrees only for table lookup.
%   Bilinear surfaces and linear curves match the pinned eom_4.m values.
%   No extrapolation or clipping: invalid model inputs stop here.
%#codegen

assert(isfinite(alpha) && isfinite(V) && isfinite(q) && isfinite(delta_e), ...
    'F16:NonfiniteModelInput');
assert(V > 0, 'F16:NonpositiveAirspeed');
assert(alpha >= p.alpha_grid_deg(1)*pi/180 && ...
       alpha <= p.alpha_grid_deg(20)*pi/180, 'F16:AoAOutsideData');
assert(delta_e >= p.de_grid_deg(1)*pi/180 && ...
       delta_e <= p.de_grid_deg(5)*pi/180, 'F16:StabilatorOutsideData');

a = alpha*180/pi;
e = delta_e*180/pi;
ia = 1;
ie = 1;
for k = 2:19
    if a >= p.alpha_grid_deg(k), ia = k; end
end
for k = 2:4
    if e >= p.de_grid_deg(k), ie = k; end
end
da = p.alpha_grid_deg(ia+1) - p.alpha_grid_deg(ia);
de = p.de_grid_deg(ie+1) - p.de_grid_deg(ie);
wa = (a-p.alpha_grid_deg(ia))/da;
we = (e-p.de_grid_deg(ie))/de;

cx = surface(p.CX0, ia, ie, wa, we);
cz = surface(p.CZ0, ia, ie, wa, we);
cm = surface(p.CM0, ia, ie, wa, we);
damping = (1-wa)*p.D(:,ia) + wa*p.D(:,ia+1);
qhat = p.c*q/(2*V);

coeff = [cx + qhat*damping(1); cz + qhat*damping(2); ...
         cm + damping(3) + qhat*damping(4)];
cg_shift = 0.35-p.cg;
coeff(3) = coeff(3) + cg_shift*coeff(2);
end

function value = surface(table, ia, ie, wa, we)
lo = (1-we)*table(ia,ie) + we*table(ia,ie+1);
hi = (1-we)*table(ia+1,ie) + we*table(ia+1,ie+1);
value = (1-wa)*lo + wa*hi;
end
