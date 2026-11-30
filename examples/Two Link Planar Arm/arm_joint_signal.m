function [Ch, Dh, Dxuh, Ddh] = arm_joint_signal()
%ARM_JOINT_SIGNAL One-stage joint-position constraint coefficients.
%   [Ch,Dh,Dxuh,Ddh] = ARM_JOINT_SIGNAL() defines the 2-by-1 signal
%   h = [q1;q2] = Ch*x, in rad, for x=[q1;q2;dq1;dq2]. Ch is 2-by-4.
%   The 2-by-2 current and previous torque terms and the known-input
%   term are absent. The same matrices apply at every predicted stage.

Ch = [1, 0, 0, 0;
      0, 1, 0, 0];
Dh = [];
Dxuh = [];
Ddh = [];
end
