function [A,B,Bd,M,d] = arm_dynamics(x)
% One stage at x=[q1;q2;w1;w2] (absolute rad and rad/s).
% M*xdot=A*x+B*tau+Bd*d, with torque and gravity forcing in N m.
p1 = 5.6794; p2 = 1.473; p3 = 1.7985;
p4 = 0.4; p5 = 0.4; p6 = 2; p7 = 1;
s = p2*sin(x(1)-x(2));
b = p2*cos(x(1)-x(2));
M = blkdiag(eye(2),[p1 b;b p3]);
A = [zeros(2) eye(2); 0 0 -p6 -s*x(4); 0 0 p6+s*x(3) -p6];
Bd = [zeros(2);eye(2)];
B = p7*Bd;
d = [p4*sin(x(1)); p5*sin(x(2))];
end
