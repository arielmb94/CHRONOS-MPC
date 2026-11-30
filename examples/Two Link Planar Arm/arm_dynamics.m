function [Ac, Bc, Bdc, M] = arm_dynamics(x_schedule, p)
%ARM_DYNAMICS One-stage exact state-scheduled arm coefficients.
%   [Ac,Bc,Bdc,M] = ARM_DYNAMICS(x_schedule,p) returns one 4-by-4 state
%   matrix, one 4-by-2 torque matrix, absent known-input matrix ([]),
%   and one 4-by-4 inertia matrix for M*xdot = Ac*x + Bc*u.
%   x_schedule = [q1; q2; dq1; dq2] is 4-by-1 with units
%   [rad; rad; rad/s; rad/s]. u = [tau1; tau2] is 2-by-1 in the model's
%   torque units. p comes from ARM_PARAMETERS. The coefficients match
%   the nonlinear equations at the scheduled state, including q1=q2=0.
%   For online operation, evaluate once from the measured state and hold
%   the schedule fixed during a solve. If a predicted state schedule is
%   available, assemble one matching Ac and M page per dynamics stage.
%#codegen

q1 = x_schedule(1);
q2 = x_schedule(2);
dq1 = x_schedule(3);
dq2 = x_schedule(4);
q_delta = q1-q2;
c_delta = cos(q_delta);
s_delta = sin(q_delta);

M = [1, 0, 0, 0;
     0, 1, 0, 0;
     0, 0, p.p1, p.p2*c_delta;
     0, 0, p.p2*c_delta, p.p3];

Ac = [0, 0, 1, 0;
      0, 0, 0, 1;
      p.p4*sin_over_angle(q1), 0, -p.p6, -p.p2*s_delta*dq2;
      0, p.p5*sin_over_angle(q2), p.p2*s_delta*dq1+p.p6, -p.p6];

Bc = [0, 0;
      0, 0;
      p.p7, 0;
      0, p.p7];
Bdc = [];
end

function y = sin_over_angle(q)
% Exact continuous extension of sin(q)/q at zero.
if q == 0
    y = 1;
else
    y = sin(q)/q;
end
end
