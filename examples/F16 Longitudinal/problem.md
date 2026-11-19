# F-16 longitudinal climb and airspeed control

I want to control the longitudinal motion of an F-16 simulation using stabilator
deflection and engine thrust. Starting from steady level flight, the aircraft
should enter a shallow climb, reduce its airspeed, and then level off at the new
speed. The controller should coordinate both inputs, avoid excessive angle of
attack and pitch rate, and keep actuator commands within their limits.

## Model and scope

Use the supplied four-state longitudinal model. All required plant equations,
parameters, aerodynamic tables, interpolation routines, trim calculation, and
reference signals are available in this directory; no external repository
checkout or inspection is needed.

### Supplied files

| File | Interface and purpose |
| --- | --- |
| [f16_parameters.m](f16_parameters.m) | `p = f16_parameters()` returns physical constants, aerodynamic grids, and numerical tables. |
| [f16_aerodynamics.m](f16_aerodynamics.m) | `coeff = f16_aerodynamics(alpha, V, q, delta_e, p)` returns `[CX; CZ; CM]`. |
| [f16_dynamics.m](f16_dynamics.m) | `xdot = f16_dynamics(x, u, p)` returns the four continuous-time nonlinear state derivatives. |
| [f16_trim.m](f16_trim.m) | `[x_trim, u_trim, residual] = f16_trim(p)` computes the initial level-flight equilibrium and returns its dynamics residual. |
| [f16_reference.m](f16_reference.m) | `r = f16_reference(t)` returns `[gamma_ref; V_ref]` at scalar time `t` in seconds. |

These five files are the supplied model resources. Reuse them rather than
recreating the tables or importing another F-16 model.

### Requested work

Create the controller initialization function and a Markdown report explaining
the decisions and remaining assumptions. Add a function to produce the
controller's model matrices if needed. Ask me about unspecified design choices
that are needed to complete the initialization.


Assume symmetric flight, zero sideslip, constant mass and center of gravity,
and direct application of stabilator and thrust commands. Engine and actuator
lags are not included. All four states are available as measurements or
estimates. There is no wind in this benchmark.

Use the source model's constant density at a nominal altitude of 9144 m.
Altitude is not a state: the requested climb is a flight-path-angle maneuver
under this fixed-density approximation, not altitude tracking or capture.

## States and inputs

$$
x=\begin{bmatrix}\alpha\\V\\q\\\theta\end{bmatrix},
\qquad
u=\begin{bmatrix}\delta_e\\T\end{bmatrix}.
$$

| Symbol | Meaning | Unit |
| --- | --- | --- |
| $\alpha$ | Angle of attack | rad |
| $V$ | True airspeed | m/s |
| $q$ | Body pitch rate | rad/s |
| $\theta$ | Pitch attitude | rad |
| $\delta_e$ | Stabilator deflection, with the source model's sign convention | rad |
| $T$ | Engine thrust | N |

The flight-path angle is

$$
\gamma=\theta-\alpha.
$$

Positive $\gamma$ means climbing. Center of gravity is fixed at 25% of mean
aerodynamic chord; it is not an optimized input. The supplied dynamics function
accepts `[delta_e; T]` with stabilator deflection in radians and thrust in
newtons. Center of gravity is stored as `p.cg = 0.25`. All angle conversions
needed for table lookup are handled internally; do not convert the function
inputs to degrees.

## Continuous-time dynamics

Define dynamic pressure $\bar Q=\tfrac12\rho V^2$. The equations are

$$
\dot\alpha=q+
\frac{\bar Q S(C_Z\cos\alpha-C_X\sin\alpha)
-T\sin\alpha+mg\cos(\theta-\alpha)}{mV},
$$

$$
\dot V=
\frac{\bar Q S(C_X\cos\alpha+C_Z\sin\alpha)
+T\cos\alpha-mg\sin(\theta-\alpha)}{m},
$$

$$
\dot q=\frac{\bar Q S\bar c\,C_M}{I_y},
\qquad \dot\theta=q.
$$

## Aerodynamic coefficients

Retain the numerical tables in `f16_parameters.m`; they are part of the
model, not free tuning parameters. With $\hat q=\bar c q/(2V)$,

$$
\begin{aligned}
C_X&=C_{X,0}(\alpha,\delta_e)+\hat q\,C_{Xq}(\alpha),\\
C_Z&=C_{Z,0}(\alpha,\delta_e)+\hat q\,C_{Zq}(\alpha),\\
C_M&=C_{M,0}(\alpha,\delta_e)+\Delta C_M(\alpha)
+\hat q\,C_{Mq}(\alpha)+C_Z(0.35-0.25).
\end{aligned}
$$

| Data | Local storage and convention |
| --- | --- |
| Base $C_X,C_Z,C_M$ surfaces | `p.CX0`, `p.CZ0`, `p.CM0`; rows follow angle of attack, columns follow stabilator deflection |
| Stabilator grid | `p.de_grid_deg`: $[-25,-10,0,10,25]$ degrees |
| Angle-of-attack grid | `p.alpha_grid_deg`: $-20$ to $90$ degrees, with nonuniform spacing |
| $C_{Xq},C_{Zq},\Delta C_M,C_{Mq}$ | Rows 1, 2, 3, and 4 of `p.D`, respectively; columns follow angle of attack |
| Interpolation | `f16_aerodynamics`: linear curves and bilinear surfaces |

Use the supplied aerodynamic function with angles in radians. No extrapolation
beyond these tables is part of this benchmark; the function rejects evaluations
outside the data domain rather than clipping them.

## Physical parameters

| Parameter | Meaning | Value |
| --- | --- | --- |
| $S$ | Wing reference area | $27.87$ m$^2$ |
| $\bar c$ | Mean aerodynamic chord | $3.4503$ m |
| $m$ | Aircraft mass | $9300$ kg |
| $I_y$ | Pitch moment of inertia | $75674$ kg m$^2$ |
| $g$ | Gravitational acceleration | $9.81$ m/s$^2$ |
| $\rho$ | Constant air density | $0.458312441644953$ kg/m$^3$ |
| $x_{\mathrm{cg}}/\bar c$ | Center-of-gravity position | $0.25$ |

## Initial condition

Start from steady level flight at $V=200$ m/s and the specified center of
gravity. The initial angle of attack, stabilator, and thrust must be the
low-angle-of-attack trim solution of the supplied model:

$$
x(0)=\begin{bmatrix}\alpha_{\mathrm{trim}}\\200\\0\\\alpha_{\mathrm{trim}}\end{bmatrix},
\qquad
u(0^-)=\begin{bmatrix}\delta_{e,\mathrm{trim}}\\T_{\mathrm{trim}}\end{bmatrix},
$$

$$
\dot\alpha=0,\qquad \dot V=0,\qquad \dot q=0.
$$

Use `f16_trim(p)` to obtain this equilibrium within the operating and input
limits below. Its `u_trim` is also the command applied immediately before the
first controller step. Compute the numerical trim from the supplied local
tables rather than hard-coding it. If no admissible trim is found, report that
before proceeding.

For level flight with $q=0$ and $\theta=\alpha$, the rotated force balances
used by the trim calculation are

$$
\bar Q S C_Z+mg\cos\alpha=0,\qquad
T=-\bar Q S C_X+mg\sin\alpha.
$$

The gravity term in the thrust equation is **positive**. This sign follows
from the $\dot\alpha$ and $\dot V$ equations above and is important when
checking whether the trim thrust lies within $[0,50000]$ N.

## Requested maneuver

Run the maneuver for 40 seconds. References are known in advance and interpolate
linearly between the listed times; hold the final values after 30 seconds.

| Time [s] | Flight-path-angle reference | Airspeed reference [m/s] |
| ---: | --- | ---: |
| 0 | $0$ rad | 200 |
| 5 | $0$ rad | 200 |
| 10 | $\pi/60$ rad ($3^\circ$) | 200 |
| 15 | $\pi/60$ rad | 190 |
| 25 | $\pi/60$ rad | 190 |
| 30 | $0$ rad | 190 |
| 40 | $0$ rad | 190 |

Track $\gamma$ and $V$. Do not prescribe a zero angle of attack or zero pitch
attitude during the climb: those states must take values consistent with the
requested flight path and aircraft dynamics.

## Constraints

The following are simulation-benchmark requirements, not certified aircraft
operating limits.

| Quantity | Bound | Requirement |
| --- | --- | --- |
| Stabilator $\delta_e$ | $[-5\pi/36,5\pi/36]$ rad ($\pm25^\circ$) | Hard command bound; within the source deflection grid |
| Thrust $T$ | $[0,50000]$ N | Hard command bound chosen for this benchmark |
| Angle of attack $\alpha$ | $[-\pi/36,\pi/12]$ rad ($-5^\circ$ to $15^\circ$) | Desired operating envelope |
| Airspeed $V$ | $[170,220]$ m/s | Desired operating envelope |
| Pitch rate $q$ | $[-\pi/18,\pi/18]$ rad/s ($\pm10^\circ$/s) | Desired operating envelope |

Strongly penalize and report excursions outside the desired state envelopes;
small temporary excursions may be accepted to preserve recovery. Input bounds
must be respected. Keep all model evaluations within the aerodynamic data
domain and at positive airspeed.

## Objectives and remaining choices

- Prioritize tracking the flight-path angle and airspeed.
- Dampen unnecessary pitch-rate oscillations.
- Penalize successive changes in stabilator and thrust commands.
- Prefer lower thrust when tracking and envelope performance are comparable.
- Evaluate tracking errors, peak angle of attack and pitch rate, envelope
  excursions, command saturation, and total command variation.

Sampling interval, prediction horizon, numerical weights, and any additional
command-increment limits have not been selected. The two inputs have different
units and scales. No fuel-flow model or physical actuator-rate model is assumed.

## Source and benchmark choices

The supplied plant equations, aerodynamic data, and physical parameters were
adapted from `MATLAB/Open loop/4th order/eom_4.m` in the
[F-16 Bristol repository](https://github.com/duchn7/F-16_Bristol), revision
`061019ed152583aa3174e30540a9ff8651dad63d`. This is provenance only; use the local
files above to implement this case. The local interface uses SI units and fixes
center of gravity in the parameter structure. The 200 m/s level-flight
trim condition matches the source trim example. The reference maneuver,
thrust limit, state envelopes, and controller objectives are proposed for this
new case. No controller design or model-translation method is prescribed.
