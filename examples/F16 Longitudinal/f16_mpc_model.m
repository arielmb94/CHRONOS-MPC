function [Ac, Bc, Bdc, d_model] = f16_mpc_model(x_schedule, u_schedule, p)
%F16_MPC_MODEL One-stage affine Taylor model of the supplied F-16 plant.
%   [Ac,Bc,Bdc,d_model] = F16_MPC_MODEL(x_schedule,u_schedule,p) gives
%       xdot = Ac*x + Bc*u + Bdc*d_model,  d_model = 1.
%   x_schedule is 4-by-1 [alpha(rad); V(m/s); q(rad/s); theta(rad)].
%   u_schedule is 2-by-1 [delta_e(rad); T(N)], normally the last applied
%   commands. Ac is 4-by-4, Bc is 4-by-2, Bdc is 4-by-1, and d_model
%   is scalar. Each call returns exactly one stage's coefficients. The
%   local Jacobian is exact inside an aerodynamic interpolation cell;
%   at a table knot the derivative from the selected interpolation cell
%   is used.
%   Supply the same x_schedule and u_schedule to all coefficients in a
%   stage. Reevaluate at each measured operating point for online use.
%   The aerodynamic function rejects nonpositive V, out-of-grid alpha,
%   and out-of-grid delta_e; no extrapolation or clipping occurs here.
%#codegen

alpha = x_schedule(1);
V = x_schedule(2);
q = x_schedule(3);
theta = x_schedule(4);
delta_e = u_schedule(1);
T = u_schedule(2);

% Reuse the supplied plant and aerodynamic model for values. Compute exact
% derivatives of their piecewise bilinear and linear table interpolants.
coeff = f16_aerodynamics(alpha, V, q, delta_e, p);
f0 = f16_dynamics(x_schedule, u_schedule, p);
CX = coeff(1); CZ = coeff(2); CM = coeff(3);

alpha_deg = alpha*180/pi;
de_deg = delta_e*180/pi;
ia = 1;
ie = 1;
for k = 2:19
    if alpha_deg >= p.alpha_grid_deg(k), ia = k; end
end
for k = 2:4
    if de_deg >= p.de_grid_deg(k), ie = k; end
end
da = p.alpha_grid_deg(ia+1)-p.alpha_grid_deg(ia);
de = p.de_grid_deg(ie+1)-p.de_grid_deg(ie);
wa = (alpha_deg-p.alpha_grid_deg(ia))/da;
we = (de_deg-p.de_grid_deg(ie))/de;

[CX0_a, CX0_de] = surface_slopes(p.CX0, ia, ie, wa, we, da, de);
[CZ0_a, CZ0_de] = surface_slopes(p.CZ0, ia, ie, wa, we, da, de);
[CM0_a, CM0_de] = surface_slopes(p.CM0, ia, ie, wa, we, da, de);
damping = (1-wa)*p.D(:,ia)+wa*p.D(:,ia+1);
damping_a = (p.D(:,ia+1)-p.D(:,ia))*(180/pi)/da;
qhat = p.c*q/(2*V);
qhat_q = p.c/(2*V);
cg_shift = 0.35-p.cg;

CX_a = CX0_a+qhat*damping_a(1);
CZ_a = CZ0_a+qhat*damping_a(2);
CM_a = CM0_a+damping_a(3)+qhat*damping_a(4)+cg_shift*CZ_a;
CX_de = CX0_de;
CZ_de = CZ0_de;
CM_de = CM0_de+cg_shift*CZ_de;
CX_q = qhat_q*damping(1);
CZ_q = qhat_q*damping(2);
CM_q = qhat_q*(damping(4)+cg_shift*damping(2));
CX_V = -(q/V)*CX_q;
CZ_V = -(q/V)*CZ_q;
CM_V = -(q/V)*CM_q;

ca = cos(alpha); sa = sin(alpha);
gamma = theta-alpha;
cgamma = cos(gamma); sgamma = sin(gamma);
P = 0.5*p.rho*V^2*p.S;
mg = p.m*p.g;
normal = CZ*ca-CX*sa;
axial = CX*ca+CZ*sa;
Fn = P*normal-T*sa+mg*cgamma;

Fn_a = P*(CZ_a*ca-CZ*sa-CX_a*sa-CX*ca)-T*ca+mg*sgamma;
Fn_V = (2*P/V)*normal+P*(CZ_V*ca-CX_V*sa);
Fn_q = P*(CZ_q*ca-CX_q*sa);
Fn_theta = -mg*sgamma;
Fn_de = P*(CZ_de*ca-CX_de*sa);

Fa_a = P*(CX_a*ca-CX*sa+CZ_a*sa+CZ*ca)-T*sa+mg*cgamma;
Fa_V = (2*P/V)*axial+P*(CX_V*ca+CZ_V*sa);
Fa_q = P*(CX_q*ca+CZ_q*sa);
Fa_theta = -mg*cgamma;
Fa_de = P*(CX_de*ca+CZ_de*sa);

moment_gain = P*p.c/p.Iy;
Ac = [Fn_a/(p.m*V), Fn_V/(p.m*V)-Fn/(p.m*V^2), ...
      1+Fn_q/(p.m*V), Fn_theta/(p.m*V);
      Fa_a/p.m, Fa_V/p.m, Fa_q/p.m, Fa_theta/p.m;
      moment_gain*CM_a, moment_gain*(2*CM/V+CM_V), ...
      moment_gain*CM_q, 0;
      0, 0, 1, 0];
Bc = [Fn_de/(p.m*V), -sa/(p.m*V);
      Fa_de/p.m, ca/p.m;
      moment_gain*CM_de, 0;
      0, 0];

% Keep the original physical coordinates and the exact scheduled value.
Bdc = f0-Ac*x_schedule-Bc*u_schedule;
d_model = 1;
end

function [slope_a, slope_de] = surface_slopes(table, ia, ie, wa, we, da, de)
% Derivatives per radian of one bilinear table cell.
slope_a = ((1-we)*(table(ia+1,ie)-table(ia,ie)) + ...
           we*(table(ia+1,ie+1)-table(ia,ie+1)))*(180/pi)/da;
slope_de = ((1-wa)*(table(ia,ie+1)-table(ia,ie)) + ...
            wa*(table(ia+1,ie+1)-table(ia+1,ie)))*(180/pi)/de;
end
