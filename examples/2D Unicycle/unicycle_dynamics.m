function [Ac,Bc,Bdc,d] = unicycle_dynamics(x,u)
% One-stage Taylor model at x=[px;py;theta] (m,m,rad) and
% u=[v;omega] (m/s,rad/s). xdot=Ac*x+Bc*u+Bdc*d in physical coordinates.
% d is the two-component position-rate offset (m/s).
theta = x(3);
v = u(1);
c = cos(theta);
s = sin(theta);
Ac = [0 0 -v*s; 0 0 v*c; 0 0 0];
Bc = [c 0; s 0; 0 1];
Bdc = [1 0; 0 1; 0 0];
d = -Ac(1:2,3)*theta;
end
