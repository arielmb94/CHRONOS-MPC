function U = wing_airspeed(t)
%WING_AIRSPEED Prescribed airspeed at one maneuver time.
%   U = WING_AIRSPEED(t) returns U in m/s for scalar time t in seconds.
%   Evaluate at t_now + (k-1)*Ts for dynamics page k, k=1,...,N.

if t < 2
    U = 12;
elseif t < 6
    U = 12 + 0.75*(t - 2);
else
    U = 15;
end
end
