function xdot = f16_dynamics(x, u, p)
% F16_DYNAMICS Pinned four-state nonlinear plant.
%   x = [alpha; V; q; theta], u = [delta_e; T], with SI units throughout.
%   p comes from f16_parameters; CG is fixed there at 25 percent MAC.
%   Returns continuous-time state derivatives xdot (4-by-1).
%   Aerodynamic domain checks: f16_aerodynamics.
%   This nonlinear function is also available to a future plant simulator.
%#codegen

assert(all(isfinite(x)) && all(isfinite(u)), 'F16:NonfiniteModelInput');
alpha = x(1); V = x(2); q = x(3); theta = x(4);
T = u(2);
C = f16_aerodynamics(alpha, V, q, u(1), p);
ca = cos(alpha); sa = sin(alpha);
gamma = theta-alpha;
P = 0.5*p.rho*V^2*p.S;

normal = C(2)*ca-C(1)*sa;
axial = C(1)*ca+C(2)*sa;
Fn = P*normal-T*sa+p.m*p.g*cos(gamma);
Fa = P*axial+T*ca-p.m*p.g*sin(gamma);
xdot = [q+Fn/(p.m*V); Fa/p.m; P*p.c*C(3)/p.Iy; q];
end
