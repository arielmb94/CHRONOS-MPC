# 2D unicycle obstacle-avoidance problem

I want to control a vehicle moving in a plane using the unicycle kinematic
model. It starts at position $(-10,-10)$ m and must reach $(10,10)$ m while
avoiding a circular obstacle centered at the origin with radius 2 m.

## States and controls

The state is

$$
x(t)=
\begin{bmatrix}
p_x(t)\\
p_y(t)\\
\theta(t)
\end{bmatrix},
$$

where $p_x$ and $p_y$ are Cartesian coordinates in meters, and $\theta$ is
the heading angle in radians, measured counterclockwise from the positive
horizontal axis.

The control inputs are

$$
u(t)=
\begin{bmatrix}
v(t)\\
\omega(t)
\end{bmatrix},
$$

where $v$ is the longitudinal velocity in m/s and $\omega$ is the angular
velocity in rad/s.

## Continuous-time dynamics

$$
\begin{aligned}
\dot p_x(t)&=v(t)\cos\theta(t),\\
\dot p_y(t)&=v(t)\sin\theta(t),\\
\dot\theta(t)&=\omega(t).
\end{aligned}
$$

## Initial position and destination

| Quantity | Horizontal coordinate [m] | Vertical coordinate [m] |
| --- | ---: | ---: |
| Initial position | -10 | -10 |
| Destination | 10 | 10 |

The initial heading has not been specified. No particular final heading is
required.

## Obstacle

| Property | Value |
| --- | --- |
| Center | $(0,0)$ m |
| Radius | $2$ m |

The vehicle must stay outside the obstacle throughout its motion. The distance
from its position to the obstacle center is

$$
d(t)=\sqrt{p_x(t)^2+p_y(t)^2}.
$$

Require

$$
d(t)>2\ \mathrm{m}.
$$

The vehicle footprint and any additional clearance margin have not been
specified.

## Control objective

- Move from the initial position to the destination.
- Avoid the circular obstacle along the entire route.
- Choose the route around the obstacle; no intermediate waypoints are supplied.

