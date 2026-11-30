# Two-link arm with rectangular obstacle clearance

## Scenario and assumptions

[arm_init.m](arm_init.m) builds the controller at $x=(-\pi/2,-\pi/2,0,0)^T$ with holding torque $(0.4,0.4)^T$ N m. The step target is $(\pi/2,\pi/2,0,0)^T$. Both angles are absolute, measured from upward vertical, and continuous for tracking. The tunable sample interval is 0.01 s and the 60-step horizon spans 0.6 s. The controller has no intermediate reference, torque limit, speed limit, or settling deadline.

## Prediction model

[arm_dynamics.m](arm_dynamics.m) evaluates one schedule $a=(a_1,a_2,v_1,v_2)^T$ in rad and rad/s. Write $s=p_2\sin(a_1-a_2)$ and $b=p_2\cos(a_1-a_2)$. For $x=(q_1,q_2,\dot q_1,\dot q_2)^T$ and motor torque $u\in\mathbb R^2$ in N m, the descriptor equation is $M\dot x=A_c x+B_c u+B_{d,c}d$.

$$
M=\begin{bmatrix}1&0&0&0\\0&1&0&0\\0&0&p_1&b\\0&0&b&p_3\end{bmatrix},\qquad
A_c=\begin{bmatrix}0&0&1&0\\0&0&0&1\\0&0&-p_6&-sv_2\\0&0&p_6+sv_1&-p_6\end{bmatrix}.
$$

$$
B_{d,c}=\begin{bmatrix}0&0\\0&0\\1&0\\0&1\end{bmatrix},\quad
B_c=p_7 B_{d,c},\quad d=(p_4\sin a_1,p_5\sin a_2)^T.
$$

The gravity forcing $d$ is in N m. At $x=a$, the two cross-velocity terms are $-sv_2^2$ and $+sv_1^2$, recovering the supplied equations for arbitrary angles and velocities. At the start, gravity cancels the holding torque exactly. Freezing the measured schedule for a solve also freezes gravity along that horizon.

## Objectives and bounds

| Ingredient | Configuration |
| --- | --- |
| Full-state tracking | Diagonal weights $(10,10,1,1)$ on unwrapped angle and velocity errors at samples 1 through $N$, including terminal tracking. |
| Torque changes | Diagonal weights $(0.1,0.1)$ on per-sample increments in N m at samples 0 through $N-1$, beginning with the actual previous torque. All component tuning scales start at one. |
| Joint travel | Four upper inequalities encode both sides of $\lvert q_1\rvert\le\pi$ and $\lvert q_2\rvert\le2\pi$. Linear slack cost is 100 per rad. |
| Whole-arm clearance | Four upper inequalities conservatively keep the arm below the enlarged rectangle at samples 1 through $N$. Slack costs are $10^5$ per metre. Both overrides exceed the builder default of 10. The obstacle constraint is soft; increasing its slack cost penalizes violations more strongly. |

[arm_bounds.m](arm_bounds.m) returns the following single-stage signal and upper bounds. Let $q=(q_1,q_2)^T$, $\alpha=(a_1,a_2)^T$, $z(\alpha)=0.50\cos a_1+0.40\cos a_2$, and $j=(\pi,2\pi)^T$.

$$
W=\begin{bmatrix}0.50&0.40\\0.50&-0.40\\-0.50&0.40\\-0.50&-0.40\end{bmatrix},\quad
C_h=\begin{bmatrix}I_2&0_{2\times2}\\-I_2&0_{2\times2}\\W&0_{4\times2}\end{bmatrix},\quad
h_k=C_h x_k\le\begin{bmatrix}j\\j\\(0.53-z(\alpha))\mathbf1_4+W\alpha\end{bmatrix}.
$$

Both current and previous torque coefficients are zero $8\times2$ matrices. The dedicated known-input coefficient has zero columns and the signal offset is zero. The schedule enters the upper bound. Because cosine is 1-Lipschitz, the maximum of the four signed changes bounds the tip's height increase. Zero obstacle slack thus gives $z(q)\le0.53$ m. The elbow is always at or below 0.50 m. Height varies linearly along each straight segment, so both entire links satisfy the lower-face clearance condition at the checked pose, including permitted boundary contact. This sufficient condition excludes otherwise safe side and overhead poses. It does not certify the swept motion between samples.

## Discretization and control authority

At both resting endpoint poses, the frozen continuous poles are $0,0,-0.2520,-1.9733$ per second. Forward Euler at 0.01 s preserves the unit poles. Relative to $e^{0.6\lambda}$, the decaying modes have 0.019% and 1.18% less amplitude after 60 steps. These are frozen-model poles with scheduled gravity held fixed.

For every schedule, the inertia determinant is at least $p_1p_3-p_2^2>0$. The lower two rows of $\bar B=M^{-1}B_c$ form an invertible block. This block also forms the upper rows of $\bar A\bar B$, where $\bar A=M^{-1}A_c$. Hence $[\bar B,\bar A\bar B]$ has rank four. The discrete Euler pair retains rank four for any positive sample interval. Torque first changes predicted velocity and reaches position one step later.

## Online inputs

Retain the returned mpc at each solve. Supply the measured four-state column and the actually applied previous two-torque column. Refresh all continuous coefficients and the mass matrix from that state, and update the custom upper limits using the same schedule. Supply the matching two-row gravity column as d_in from stage 0 and the constant four-row target as r_in for predicted samples starting at stage 1. Each single column repeats across the horizon. An empty reference or gravity input retains its stored value, while an explicit zero column sets it to zero. Leave xN_ref_in, dz_in, and dh_in empty. The last tracking page supplies the terminal objective.

## Verification and limitations

MATLAB R2022a built the initializer and ran a 5 s nonlinear closed-loop assessment with measured-state rescheduling, zero-order-held torques, and RK4 plant steps of 1 ms. The clearance check computed the minimum Euclidean distance from either complete segment to the physical rectangle at those integration nodes. The initial physical clearance also exceeds the reported minimum.

| Five-second result | Joint 1 | Joint 2 |
| --- | ---: | ---: |
| RMS angle error (rad) | 2.7560 | 2.2314 |
| Final angle minus target (rad) | −2.7271 | −2.1774 |
| RMS velocity error (rad/s) | 0.2802 | 0.6783 |
| Final velocity (rad/s, rounded) | 0.0000 | 0.0000 |
| Total absolute torque variation (N m) | 216.0717 | 176.4883 |

The minimum sampled whole-arm clearance from the physical rectangle was **0.4430 m**. The arm came to rest short of the target with the tip approximately at the conservative height limit. The frozen local solve did not discover a coordinated passage. Target settling was not observed in 5 s. The 1 ms geometric checks provide sampled evidence only.
