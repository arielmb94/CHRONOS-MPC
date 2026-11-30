# Two-link planar arm MPC configuration

## Scenario and assumptions

The [initialization script](arm_init.m) uses the supplied state order $x=[q_1,q_2,\dot q_1,\dot q_2]^\top$ and torque order $u=[\tau_1,\tau_2]^\top$. The user selected $x(0)=0_{4\times1}$, the actually preceding torque $u(0^-)=0_{2\times1}$, a 0.05 s update interval, and a 40-step, 2 s prediction horizon. The first tracking reference is zero; subsequent references are supplied online. No torque magnitude or hard torque-increment limits were specified.

The controller tracks both joint positions and velocities and penalizes changes in both motor torques. The numerical weights are tunable starting settings because none were supplied. The per-component quadratic scales are one in each quantity's own physical or model unit, not a claim of physical normalization. Angular position and velocity reference-error scales and torque-increment scales should be tuned if meaningful values become available.

## Prediction model

Joint positions have units rad and velocities rad/s. Motor inputs retain the torque units of the supplied equations, with $p_7=1$. The [parameter function](arm_parameters.m) contains all seven supplied coefficients. The [one-stage coefficient function](arm_dynamics.m) uses the schedule $\rho=(\hat q_1,\hat q_2,\widehat{\dot q}_1,\widehat{\dot q}_2)$ and returns the complete exact direct factorization

$$
M(\rho)\dot x=A_c(\rho)x+B_cu,
$$

$$
M(\rho)=\begin{bmatrix}
1&0&0&0\\
0&1&0&0\\
0&0&p_1&p_2\cos(\hat q_1-\hat q_2)\\
0&0&p_2\cos(\hat q_1-\hat q_2)&p_3
\end{bmatrix},
$$

$$
A_c(\rho)=\begin{bmatrix}
0&0&1&0\\
0&0&0&1\\
p_4\operatorname{sinc}(\hat q_1)&0&-p_6&-p_2\sin(\hat q_1-\hat q_2)\widehat{\dot q}_2\\
0&p_5\operatorname{sinc}(\hat q_2)&p_2\sin(\hat q_1-\hat q_2)\widehat{\dot q}_1+p_6&-p_6
\end{bmatrix},
\quad
B_c=\begin{bmatrix}
0&0\\0&0\\p_7&0\\0&p_7
\end{bmatrix}.
$$

Here $\operatorname{sinc}(z)=\sin(z)/z$ for $z\ne0$ and $\operatorname{sinc}(0)=1$. There is no additive known input: $B_{d,c}$ is omitted with dimensions $4\times0$ and $d$ is absent. The lower rows reproduce the two stated Euler–Lagrange equations when the schedule matches the state. The upper rows are the kinematics. The zero-angle extension makes the model defined at the selected initial state without division by zero. The inertia determinant is $p_1p_3-p_2^2\cos^2(q_1-q_2)\ge8.0446719>0$, so the mass matrix is invertible for every joint angle.

The initialization freezes $\rho=x(0)$ across its first horizon and passes one page each of $A_c$, $B_c$, and $M$. At a later solve, the default schedule uses the current measured state for all 40 dynamics stages. If an online caller supplies predicted scheduling states, page $j=1,\ldots,40$ must evaluate $A_c$ and $M$ together from the same $\rho_j$ and describe the transition from stage $j-1$ to $j$. All pages remain fixed during that solve. Matching-schedule equality does not imply that a frozen schedule predicts the nonlinear trajectory exactly throughout the horizon.

## Objectives and bounds

CHRONOS's default output is the full state, with complete coefficients $C=I_4$, $D=0_{4\times2}$, and absent $D_d$ of size $4\times0$. The tracking reference has the specified state ordering.

| Ingredient | Configured value | Active stages |
| --- | --- | --- |
| Full-state tracking | $Q_e=\operatorname{diag}(20,20,2,2)$ | Predicted states $1,\ldots,40$, including terminal state |
| Torque increments | $R_{\Delta u}=\operatorname{diag}(1,1)$, $\Delta u_0=u_0-u(0^-)$ | Inputs $0,\ldots,39$ |
| Joint-position envelope | $[-\pi,-2\pi]^\top\le[q_1,q_2]^\top\le[\pi,2\pi]^\top$ rad | Predicted states $1,\ldots,40$ |

Each diagonal quadratic coefficient is $w_i/s_i^2$, with $s_i=1$ in the corresponding signal unit. The position weights have inverse-radian-squared cost units, the velocity weights have inverse-$(\mathrm{rad/s})$-squared units, and increment weights have inverse squared torque-unit-per-sample units. The matrices are symmetric positive semidefinite. No absolute torque-effort cost, torque travel bound, or hard rate bound is added. The final full-state tracking page supplies a terminal objective on all four state components; there is no separate terminal-state ingredient. The commented terminal initializer in the script would require a chosen positive definite $P$, and its `true` argument would reuse the full-state tracking reference.

Only two of four state components have bounds, so a custom signal selects them without inventing velocity bounds. The complete affine custom constraint from [arm_joint_signal.m](arm_joint_signal.m) is

$$
h_k=C_hx_k+D_hu_k+D_{xu,h}u_{k-1}+D_{dh}d_{h,k},
\qquad
C_h=\begin{bmatrix}1&0&0&0\\0&1&0&0\end{bmatrix},
\quad D_h=0_{2\times2},\quad D_{xu,h}=0_{2\times2},\quad D_{dh}=0_{2\times0},
\quad h_k=\begin{bmatrix}q_{1,k}\\q_{2,k}\end{bmatrix}.
$$

CHRONOS implements these joint-position bounds as soft sampled constraints. With zero slack, satisfying them establishes that the predicted positions at stages $1,\ldots,40$ lie within the stated intervals; it does not bound motion between samples or guarantee that the nonlinear plant remains inside the intervals. Both sides use the builder's default linear slack penalty $\min(50,\lambda_{\max}(Q_e))=20$ in cost per radian of violation. Finite penalties permit excursions; increasing the associated slack cost discourages violations more strongly.

## Discretization and control authority

CHRONOS uses the Tustin continuous-model initializer at $T_s=0.05$ s:

$$
\left(M-\frac{T_s}{2}A_c\right)x_{k+1}
=\left(M+\frac{T_s}{2}A_c\right)x_k+T_sB_cu_k.
$$

A numerical frozen-model pole check compared the exact map $e^{T_s\lambda}$ with forward Euler $1+T_s\lambda$ and Tustin $(1+T_s\lambda/2)/(1-T_s\lambda/2)$ at the zero initial state, $(q_1,q_2,\dot q_1,\dot q_2)=(\pi,2\pi,0,0)$, and a representative moving point $(\pi/2,-\pi/2,1,-1)$. At zero, the fastest pole is approximately $-2.11979$ s$^{-1}$: exact sampled magnitude $0.899434$, forward Euler $0.894010$, and Tustin $0.899345$. Across the 2 s prediction horizon, forward Euler predicts about 21.5% less amplitude than the exact frozen mode; Tustin differs by about 0.4%. At the other checked points, forward Euler's largest 2 s amplitude differences are about 5.0% and 6.9%, while Tustin stays within about 0.1%. The zero-schedule model also has a genuinely growing mode near $0.14983\pm0.02663i$ s$^{-1}$, retained by Tustin. The material damping distortion at the selected sample interval motivates Tustin; these checks do not establish nonlinear closed-loop behavior.

The model has full frozen-state control authority wherever $p_7\ne0$ and the inertia matrix is invertible. Let $H$ be the lower-right $2\times2$ inertia block. For the explicit continuous pair $(\bar A,\bar B)=(M^{-1}A_c,M^{-1}B_c)$, the lower $2\times2$ block of $\bar B$ is $G=p_7H^{-1}$. The upper blocks of $[\bar B,\bar A\bar B]$ are $[0,G]$, so that $4\times4$ submatrix has rank four whenever $G$ is nonsingular. The stated parameters satisfy this for all joint angles, independently of scheduled velocities. Tustin preserves controllability at the checked nonsingular operating points; the initial frozen 40-step horizon is reachable. Both torques affect accelerations directly and positions through the kinematic rows. This rank result does not quantify achievable tracking with unspecified torque limits or a frozen nonlinear schedule.

## Online inputs

For each solve, supply the current measured or estimated $4\times1$ state in the specified order and the $2\times1$ torque vector actually applied before the sample. Recompute [arm_dynamics.m](arm_dynamics.m) from that state and [arm_parameters.m](arm_parameters.m), then pass the complete $A_c$, $B_c$, empty $B_{d,c}$, $T_s$, and $M$ to `update_mpc_dyn_continuous_tustin`; retain its returned `mpc`. No `d_in`, `dz_in`, or `dh_in` forecast is configured, so leave them empty. Explicit zeros in those nonexistent channels add no model input.

Provide $r_{\rm in}$ as a $4\times1$ constant reference or a $4\times L$ trajectory, with its first column targeting predicted state stage 1 and, when $L=40$, its final column targeting terminal stage 40. A short reference repeats its last column. The script prepares an explicit zero reference for the first solve. An empty `r_in` retains the previously stored reference, so pass explicit zeros when resetting a nonzero target. There is no separate `xN_ref_in` terminal argument. Retain the `mpc` returned by each solve and use the actual applied motor torques as the next `u_prev`.

## Verification and limitations

Static algebra checked the mass-matrix kinematic rows, both Coriolis and friction signs, both gravity signs, and the torque input rows against the supplied equations. The direct factorization matches the physical mass-equation right-hand side at a matching schedule, including the zero initial state and representative nonzero states. Matrix and signal dimensions, optional-channel activation, stage placement, and CHRONOS API calls were reviewed against the public guide and MATLAB help. The inertia, pole, and controllability calculations above were evaluated algebraically or with standalone numerical arithmetic. MATLAB execution and closed-loop validation were not performed.

Actual tracking errors, joint-limit excursions, and torque-command variation are pending closed-loop evaluation. The reference trajectory after the first zero target is an online input. The position limits are soft, no actuator torque bounds were provided, and a frozen schedule can lose accuracy after large joint motion. No stability or performance guarantee is established by this initialization.
