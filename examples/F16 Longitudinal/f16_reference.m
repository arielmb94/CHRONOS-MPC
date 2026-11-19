function r = f16_reference(t)
% F16_REFERENCE Maneuver target [gamma (rad); V (m/s)] at scalar time t [s].
%   Piecewise linear at the problem.md knots; hold endpoints outside [0,40].
%#codegen

times = [0, 5, 10, 15, 25, 30, 40];
gamma = [0, 0, pi/60, pi/60, pi/60, 0, 0];
speed = [200, 200, 200, 190, 190, 190, 190];
assert(isfinite(t), 'F16:NonfiniteReferenceTime');
tc = min(max(t, times(1)), times(7));
i = 1;
for k = 2:6
    if tc >= times(k), i = k; end
end
w = (tc-times(i))/(times(i+1)-times(i));
r = [(1-w)*gamma(i)+w*gamma(i+1); ...
     (1-w)*speed(i)+w*speed(i+1)];
end
