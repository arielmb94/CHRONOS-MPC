function [Ac, Bc, Bdc, M] = wing_dynamics(x_schedule, U, p)
%WING_DYNAMICS One-stage continuous LPV wing coefficients.
%   [Ac,Bc,Bdc,M] = WING_DYNAMICS(x_schedule,U,p) returns the 4-by-4
%   state coefficient, 4-by-1 flap coefficient, absent known-input
%   coefficient ([]), and 4-by-4 mass matrix in
%       M*xdot = Ac*x + Bc*beta.
%   x_schedule is [h; alpha; hdot; alphadot] at one scheduling point,
%   with units [m; rad; m/s; rad/s]. U is one airspeed in m/s and must
%   be positive. p comes from WING_PARAMETERS. Only h and alpha schedule
%   the stiffness; U schedules the aerodynamic coefficients. A single
%   call returns one horizon page. At a matching x_schedule and U, this
%   direct factorization reproduces the nonlinear continuous equations.
%   For online use, evaluate one matching x_schedule and forecast U per
%   stage, then assemble fixed-size coefficient pages before the update.

h = x_schedule(1);
alpha = x_schedule(2);
b = p.b;
rho = p.rho;

k_h = p.k_h_linear*(1 + p.k_h_quadratic*h^2);
k_alpha = p.k_alpha_linear*(1 + p.k_alpha_1*alpha ...
              + p.k_alpha_2*alpha^2 + p.k_alpha_3*alpha^3 ...
              + p.k_alpha_4*alpha^4);

M = [1, 0, 0, 0;
     0, 1, 0, 0;
     0, 0, p.m_t, p.m_w*p.x_alpha*b;
     0, 0, p.m_w*p.x_alpha*b, p.I_alpha];

Ac = [0, 0, 1, 0;
      0, 0, 0, 1;
      -k_h, -rho*U^2*b*p.c_Lalpha, ...
      -p.c_h-rho*U*b*p.c_Lalpha, ...
      -rho*U*b^2*p.c_Lalpha*p.abar;
      0, -k_alpha+rho*U^2*b^2*p.c_malpha, ...
      rho*U*b^2*p.c_malpha, ...
      -p.c_alpha+rho*U*b^3*p.c_malpha*p.abar];

Bc = [0; 0; -rho*U^2*b*p.c_Lbeta; ...
      rho*U^2*b^2*p.c_mbeta];
Bdc = [];
end
