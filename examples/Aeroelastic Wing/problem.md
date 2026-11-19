# Aeroelastic wing vibration suppression

I want to suppress the plunge and pitch oscillations of a flexible wing section
using a single trailing-edge flap. The wing starts with a displacement and pitch
disturbance while the incoming airspeed increases. The controller should return
the wing to its undeflected equilibrium, limit its motion, and avoid excessive
or abrupt flap commands.

## States, input, and measurements

Use the state ordering

$$
x(t)=\begin{bmatrix}h(t)\\\alpha(t)\\\dot h(t)\\\dot\alpha(t)\end{bmatrix}.
$$

| Quantity | Meaning | Unit |
| --- | --- | --- |
| $h$ | Plunge displacement, positive downward | m |
| $\alpha$ | Pitch angle, equal to angle of attack in this model | rad |
| $\dot h$ | Plunge velocity | m/s |
| $\dot\alpha$ | Pitch angular velocity | rad/s |
| $u=\beta$ | Trailing-edge flap deflection | rad |
| $U$ | Incoming airspeed | m/s |

Assume all four states and the current airspeed are available to the controller.
For this benchmark, the commanded flap deflection is applied directly: actuator
lag is neglected. Airspeed is an externally imposed quantity, not a control
input. Angles in all model equations are in radians.

## Continuous-time dynamics

The coupled plunge and pitch equations are

$$
\begin{bmatrix}
m_t & m_w x_\alpha b\\
m_w x_\alpha b & I_\alpha
\end{bmatrix}
\begin{bmatrix}\ddot h\\\ddot\alpha\end{bmatrix}
+\begin{bmatrix}c_h&0\\0&c_\alpha\end{bmatrix}
\begin{bmatrix}\dot h\\\dot\alpha\end{bmatrix}
+\begin{bmatrix}k_h(h)h\\k_\alpha(\alpha)\alpha\end{bmatrix}
=\begin{bmatrix}-L\\M_a\end{bmatrix}.
$$

The nonlinear structural stiffnesses are

$$
k_h(h)=2844\left(1+0.9h^2\right),
$$

$$
k_\alpha(\alpha)=2.82\left(
1-22.1\alpha+1315.5\alpha^2-8580\alpha^3+17289.7\alpha^4
\right).
$$

Use these empirical expressions with $h$ in meters and $\alpha$ in radians.
The resulting restoring force and moment are $k_h(h)h$ and
$k_\alpha(\alpha)\alpha$.

The quasi-steady aerodynamic lift and pitching moment are

$$
L=\rho U^2 b c_{L\alpha}
\left(\alpha+\frac{\dot h}{U}+\bar a b\frac{\dot\alpha}{U}\right)
+\rho U^2 b c_{L\beta}\beta,
$$

$$
M_a=\rho U^2 b^2 c_{m\alpha}
\left(\alpha+\frac{\dot h}{U}+\bar a b\frac{\dot\alpha}{U}\right)
+\rho U^2 b^2 c_{m\beta}\beta,
\qquad \bar a=0.5-a.
$$

Here $L$ is in newtons and $M_a$ is in N m. Use the signs in the equations
above for the lift, moment, and flap deflection.

## Physical parameters

| Symbol | Meaning | Value |
| --- | --- | --- |
| $a$ | Nondimensional midchord-to-elastic-axis offset | $-0.6847$ |
| $b$ | Wing semichord | $0.135$ m |
| $m_t$ | Total mass of wing and flap | $12.387$ kg |
| $m_w$ | Wing mass | $2.049$ kg |
| $x_\alpha$ | Nondimensional elastic-axis-to-center-of-mass offset | $[0.0873\ \mathrm{m}-b(1+a)]/b$ |
| $I_\alpha$ | Pitch moment of inertia | $m_w x_\alpha^2b^2+0.0517\ \mathrm{kg\,m^2}$ |
| $c_h$ | Plunge damping coefficient | $27.43$ kg/s |
| $c_\alpha$ | Pitch damping coefficient | $0.036$ kg m$^2$/s |
| $c_{L\alpha}$ | Lift coefficient slope with angle of attack | $6.28$ rad$^{-1}$ |
| $c_{m\alpha}$ | Pitching-moment coefficient slope with angle of attack | $(0.5+a)c_{L\alpha}$ |
| $c_{L\beta}$ | Lift coefficient slope with flap deflection | $3.358$ rad$^{-1}$ |
| $c_{m\beta}$ | Pitching-moment coefficient slope with flap deflection | $-1.94$ rad$^{-1}$ |
| $\rho$ | Air density | $1.225$ kg/m$^3$ |

## Operating scenario

Start at

$$
x(0)=\begin{bmatrix}-0.01\\\pi/18\\0\\0\end{bmatrix},
\qquad \beta(0^-)=0.
$$

Thus the initial plunge is $-1$ cm and the initial pitch is $10^\circ$.
Both velocities initially vanish.

Run the maneuver for 12 seconds. The prescribed airspeed is

$$
U(t)=
\begin{cases}
12\ \mathrm{m/s}, & 0\le t<2\ \mathrm{s},\\
12\ \mathrm{m/s}+(0.75\ \mathrm{m/s^2})(t-2\ \mathrm{s}),
& 2\ \mathrm{s}\le t<6\ \mathrm{s},\\
15\ \mathrm{m/s}, & t\ge6\ \mathrm{s}.
\end{cases}
$$

This airspeed profile is known in advance. Treat the aerodynamic equations as
instantaneous quasi-steady relations evaluated at the current $U(t)$; no
additional unsteady aerodynamic or gust-force model is included.

## Control objectives

- Return $h$, $\alpha$, $\dot h$, and $\dot\alpha$ to zero and suppress renewed
  oscillations during the airspeed increase.
- Penalize plunge and pitch excursions, with velocity penalties to encourage
  damping.
- Penalize large flap deflections and successive command increments
  $\Delta\beta_k=\beta_k-\beta_{k-1}$.
- Prioritize vibration suppression over small control effort when they compete.

Use a control update interval of $0.01$ s. The prediction horizon and numerical
objective weights have not been selected.

## Constraints and desired motion envelope

| Quantity | Requirement | Interpretation |
| --- | --- | --- |
| Flap deflection | $-\pi/18\le\beta\le\pi/18$ rad | Actuator travel limit of $\pm10^\circ$; must be respected |
| Plunge | $-0.03\le h\le0.03$ m | Desired motion envelope |
| Pitch | $-\pi/12\le\alpha\le\pi/12$ rad | Desired motion envelope of $\pm15^\circ$ |

The plunge and pitch envelopes are performance limits for this benchmark, not
certified structural limits. Temporary excursions may be accepted if necessary
to recover the wing, but should be strongly penalized and reported. No hard
velocity or flap-rate limits are specified.

## Desired evaluation

Assess recovery over the full maneuver using peak plunge and pitch, residual
oscillations after the airspeed ramp, time spent outside the desired envelopes,
maximum flap deflection, and command variation. These are evaluation goals, not
assumed performance guarantees.

## Model source and scenario choices

The structural and aerodynamic equations and physical parameters come from
Section 2.1, equations (1)-(3), and Table 1 of B. Sun, X. Wang, and E.-J. van
Kampen, *Event-triggered intelligent critic control with input constraints
applied to a nonlinear aeroelastic system*, Aerospace Science and Technology
120 (2022), 107279, DOI: 10.1016/j.ast.2021.107279.

The initial wing displacement and pitch and the $10^\circ$ input bound follow
the paper's simulation setup. The 100 Hz control update rate is chosen to match
its sensing rate. Direct flap actuation, the 12-second airspeed maneuver, the
motion envelopes, and the command-increment objective are choices for this
new benchmark. The paper's separate actuator dynamics and controller design
are not part of the model specified here.
