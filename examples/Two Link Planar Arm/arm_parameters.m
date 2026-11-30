function p = arm_parameters()
%ARM_PARAMETERS Physical coefficients of the two-link planar arm model.
%   p = ARM_PARAMETERS() returns a fixed-field structure shared by the
%   initialization script and one-stage model coefficient function.

p.p1 = 5.6794;
p.p2 = 1.473;
p.p3 = 1.7985;
p.p4 = 0.4;
p.p5 = 0.4;
p.p6 = 2;
p.p7 = 1;
end
