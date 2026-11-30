function Ch = unicycle_obstacle(x)
% One-stage outward unit normal at x=[px;py;theta] (m,m,rad).
% Ch*x gives the signed position projection in metres.
radius = hypot(x(1),x(2));
assert(radius > 0,'Obstacle normal is undefined at the obstacle center.');
Ch = [x(1)/radius x(2)/radius 0];
end
