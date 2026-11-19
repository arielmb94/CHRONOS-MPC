# Two-link planar arm control problem

I want to configure a CHRONOS MPC controller for the two-link planar arm
described below. I want to track the angular position and angular velocity of
each joint and penalize changes in the motor torques.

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
