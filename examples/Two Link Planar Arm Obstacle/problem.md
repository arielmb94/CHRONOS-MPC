# Two-link planar arm with a forbidden workspace region

I want to move the two-link planar arm described below from a resting pose
on the left to a resting pose on the right, while avoiding a rectangular
forbidden region above its base. Both links and the end effector must remain
outside this region. I want to track the angular position and angular velocity
of each joint and penalize changes in the motor torques.

## States and controls

Use this state ordering:

$$
x(t)=
\begin{bmatrix}
q_1(t)\\
q_2(t)\\
\dot q_1(t)\\
\dot q_2(t)
\end{bmatrix}.
$$

The angular positions are in radians and the angular velocities are in rad/s.
The control inputs are the two motor torques:

$$
u(t)=\tau(t)=
\begin{bmatrix}
\tau_1(t)\\
\tau_2(t)
\end{bmatrix}.
$$

## Continuous-time dynamics

Define

$$
q(t)=\begin{bmatrix}q_1(t)\\q_2(t)\end{bmatrix},
\qquad q_\Delta(t)=q_1(t)-q_2(t).
$$

The Euler–Lagrange equations are

$$
M(q)\ddot q+c(q,\dot q)+g(q)=p_7\tau,
$$

with

$$
M(q)=
\begin{bmatrix}
p_1 & p_2\cos(q_\Delta)\\
p_2\cos(q_\Delta) & p_3
\end{bmatrix},
$$

$$
c(q,\dot q)=
\begin{bmatrix}
p_2\sin(q_\Delta)\dot q_2^2+p_6\dot q_1\\
-p_2\sin(q_\Delta)\dot q_1^2+p_6(\dot q_2-\dot q_1)
\end{bmatrix},
$$

and

$$
g(q)=
\begin{bmatrix}
-p_4\sin(q_1)\\
-p_5\sin(q_2)
\end{bmatrix}.
$$

Here, $c(q,\dot q)$ is the vector of velocity-dependent terms. Equivalently,

$$
\begin{aligned}
p_1\ddot q_1
&+p_2\cos(q_1-q_2)\ddot q_2
+p_2\sin(q_1-q_2)\dot q_2^2
+p_6\dot q_1-p_4\sin(q_1)
=p_7\tau_1,\\
p_2\cos(q_1-q_2)\ddot q_1
&+p_3\ddot q_2
-p_2\sin(q_1-q_2)\dot q_1^2
+p_6(\dot q_2-\dot q_1)-p_5\sin(q_2)
=p_7\tau_2.
\end{aligned}
$$

## Model parameters

| Parameter | Value | Physical interpretation |
| --- | ---: | --- |
| $p_1$ | 5.6794 | Inertia coefficient |
| $p_2$ | 1.473 | Inertia coupling coefficient |
| $p_3$ | 1.7985 | Inertia coefficient |
| $p_4$ | 0.4 | Gravity scaling |
| $p_5$ | 0.4 | Gravity scaling |
| $p_6$ | 2 | Friction coefficient |
| $p_7$ | 1 | Input scaling |

## Control objectives

- Track the angular position references of both joints.
- Track the angular velocity references of both joints.
- Penalize the control rate to discourage abrupt changes in either motor torque.

The reference vector follows the state ordering:

$$
x_{\mathrm{ref}}(t)=
\begin{bmatrix}
q_{1,\mathrm{ref}}(t)\\
q_{2,\mathrm{ref}}(t)\\
\dot q_{1,\mathrm{ref}}(t)\\
\dot q_{2,\mathrm{ref}}(t)
\end{bmatrix}.
$$

The torque increment between successive control samples is

$$
\Delta u_k=u_k-u_{k-1}.
$$

## Joint-position constraints

| Joint | Bounds in radians | Equivalent bounds in degrees |
| --- | --- | --- |
| $q_1$ | $-\pi\le q_1\le\pi$ | $[-180,180]$ |
| $q_2$ | $-2\pi\le q_2\le2\pi$ | $[-360,360]$ |


## Workspace geometry

Use a vertical plane with horizontal coordinate $y$ and upward coordinate $z$.
The fixed base is $P_0=(0,0)$ m. Both $q_1$ and $q_2$ are **absolute link
orientations**, measured from the upward vertical toward positive $y$;
$q_2$ is not an angle relative to link 1. Use the angle values continuously,
without wrapping them when computing tracking errors.

For this benchmark, use link lengths $L_1=0.50$ m and $L_2=0.40$ m. The elbow
and end-effector positions are

$$
P_1(q)=\begin{bmatrix}L_1\sin q_1\\L_1\cos q_1\end{bmatrix},
\qquad
P_2(q)=P_1(q)+\begin{bmatrix}L_2\sin q_2\\L_2\cos q_2\end{bmatrix}.
$$

These lengths define the collision geometry for this new benchmark. Retain
the supplied lumped dynamic coefficients $p_1,\ldots,p_7$; no masses or
inertias should be inferred from the lengths.

## Forbidden region

The physical obstacle is the rectangle

$$
\mathcal O=\{(y,z):-0.15\le y\le0.15,\quad 0.55\le z\le0.80\}\quad[\mathrm m].
$$

Model the links as line segments and reserve an additional 0.02 m clearance
on every side of the rectangle. For collision checking, use the enlarged
rectangle

$$
\mathcal O_{\mathrm{clear}}=
\{(y,z):-0.17\le y\le0.17,\quad 0.53\le z\le0.82\}\quad[\mathrm m].
$$

The whole segments $P_0P_1$ and $P_1P_2$, including their endpoints, must
remain outside the interior of $\mathcal O_{\mathrm{clear}}$ at all times.
Contact with its boundary is permitted: the specified clearance from the
physical rectangle is already included. No additional link thickness is
assumed in this benchmark.

- Avoidance applies to both links, the elbow, and the end effector.
- Checking only the end effector is insufficient.
- Collision avoidance takes priority over tracking and settling time;
  obstacle penetration is not an acceptable tracking tradeoff.
- The requirement also applies between control samples.
- Self-collision, base-body collision, and other obstacles are outside scope.

## Initial condition and target

Start at rest with both links pointing left:

$$
x(0)=\begin{bmatrix}-\pi/2\\-\pi/2\\0\\0\end{bmatrix},
\qquad P_2(0)=\begin{bmatrix}-0.90\\0\end{bmatrix}\ \mathrm m.
$$

Before the maneuver, apply the equilibrium holding command

$$
u(0^-)=p_7^{-1}g(q(0))=\begin{bmatrix}0.4\\0.4\end{bmatrix}\ \mathrm{N\,m}.
$$

At $t=0$, request the constant target

$$
x_{\mathrm{ref}}=\begin{bmatrix}\pi/2\\\pi/2\\0\\0\end{bmatrix},
\qquad P_{2,\mathrm{ref}}=\begin{bmatrix}0.90\\0\end{bmatrix}\ \mathrm m.
$$

Both endpoint configurations satisfy the obstacle-clearance requirement.
Moving both angles together directly from the initial pose to the target
would pass through the forbidden region. The controller must coordinate the
joints to avoid it; no intermediate joint or Cartesian waypoints are supplied.
The reference velocities are settling targets, not a prescribed motion path.
All four states are assumed available, and no external disturbances are imposed.

## Remaining choices and requested outcome

- Sampling time, prediction horizon, numerical cost weights, and settling-time
  target have not been selected.
- Torque and angular-velocity limits have not been specified; ask before
  adding numerical limits. The joint-position bounds above remain applicable.
- Penalize torque increments relative to the actually applied previous command.
- Explain any assumptions needed to complete the controller configuration.
- Assess joint tracking, final rest error, torque variation, and minimum
  clearance of the entire arm throughout the motion. Distinguish a sampled
  collision check from a guarantee of continuous-motion clearance.

Prepare the controller initialization and a Markdown report explaining the
choices. Include any additional model functions needed. No model-conversion
or obstacle-constraint implementation method is prescribed.

## Origin of this case

The dynamics, coefficients, state ordering, joint bounds, and joint-tracking
objectives are retained from the local [two-link planar arm problem](../Two%20Link%20Planar%20Arm/problem.md).

Whole-arm rectangular obstacle avoidance is inspired by
[`init_mpc_constraint.m` in simorxb/robotic-arm-2dof-mpc](https://github.com/simorxb/robotic-arm-2dof-mpc/blob/ad77c298a3f521aff284607bbf29f83fe276a324/init_mpc_constraint.m).
That example checks sampled points along both links and interpolated joint
configurations between prediction nodes. This case uses its own geometry,
initial condition, and target, with the local arm dynamics rather than the
external repository's robot. All equations and numerical problem data needed
for this case are given above; accessing that repository is not required.
