function [Ch,hmax] = arm_bounds(x)
% One stage at measured or scheduled absolute joint angles x(1:2) (rad).
% First four upper bounds encode the joint limits. Last four jointly
% bound the tip height (m) using |cos(q)-cos(a)| <= |q-a|.
L1 = 0.50; L2 = 0.40;
bottom = 0.53;
W = [L1 L2; L1 -L2; -L1 L2; -L1 -L2];
a = x(1:2);
tip_height = L1*cos(a(1)) + L2*cos(a(2));
Ch = [eye(2) zeros(2); -eye(2) zeros(2); W zeros(4,2)];
hmax = [pi;2*pi;pi;2*pi;bottom-tip_height+W*a];
end
