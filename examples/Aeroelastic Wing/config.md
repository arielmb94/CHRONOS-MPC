# Aeroelastic wing MPC configuration

## Scenario and assumptions

The [initialization script](wing_init.m) configures a 100 Hz controller for the [specified wing](problem.md). Its initial state is $x_0=[-0.01,\pi/18,0,0]^\top$, the last applied flap command is $\beta_{-1}=0$, and the target is the undeflected, stationary state. The run lasts 12 s. The 100-step, 1 s prediction horizon is a tunable starting choice. The commanded flap acts directly, as specified.

The initial stiffness schedule uses the measured $h_0$ and $\alpha_0$ in every horizon page. The prescribed airspeed is 12 m/s throughout this first horizon. At later sample times, hold the newly measured $h$ and $\alpha$ fixed over a solve while evaluating the known airspeed at each stage time. The coefficients are exact at a matching state and airspeed; a frozen structural schedule does not make the entire nonlinear trajectory exact.

The numerical cost weights are starting settings because the problem supplies no tuning values. The quadratic scales are currently one in each quantity's own units; they are placeholders, not physical normalization. In particular, plunge, pitch, and the two velocity tracking weights merit tuning against meaningful physical scales. The actuator and motion bounds remain in physical units.

## Prediction model

The state is $x=[h,\alpha,\dot h,\dot\alpha]^\top\in\mathbb R^4$, with units $[\mathrm m,\mathrm{rad},\mathrm{m/s},\mathrm{rad/s}]$, and the sole optimized input is $u=\beta\in\mathbb R$ in rad. The external airspeed $U$ is in m/s. Define $\rho_k=(\hat h_k,\hat\alpha_k,U_k)$, $\bar a=0.5-a$, $g=m_wx_\alpha b$, $k_h(\hat h)=2844(1+0.9\hat h^2)$, and $k_\alpha(\hat\alpha)=2.82(1-22.1\hat\alpha+1315.5\hat\alpha^2-8580\hat\alpha^3+17289.7\hat\alpha^4)$. All constants and their units are in [the problem](problem.md) and [wing_parameters.m](wing_parameters.m).

The complete continuous model is

$$
M\dot x=A_c(\rho)x+B_c(\rho)\beta,
\qquad
M=\begin{bmatrix}
1&0&0&0\\0&1&0&0\\
0&0&m_t&g\\0&0&g&I_\alpha
\end{bmatrix},
$$

$$
A_c(\rho)=\begin{bmatrix}
0&0&1&0\\
0&0&0&1\\
-k_h(\hat h)&-\rho_aU^2bc_{L\alpha}&-c_h-\rho_aUbc_{L\alpha}&-\rho_aUb^2c_{L\alpha}\bar a\\
0&-k_\alpha(\hat\alpha)+\rho_aU^2b^2c_{m\alpha}&\rho_aUb^2c_{m\alpha}&-c_\alpha+\rho_aUb^3c_{m\alpha}\bar a
\end{bmatrix},
\qquad
B_c(\rho)=\begin{bmatrix}
0\\0\\-\rho_aU^2bc_{L\beta}\\\rho_aU^2b^2c_{m\beta}
\end{bmatrix}.
$$

Here $\rho_a=1.225\,\mathrm{kg/m^3}$ denotes air density, separate from the schedule $\rho$. There is no additive known input: $B_{d,c}$ is omitted with dimensions $4\times0$, and $d$ is absent. Airspeed schedules $A_c$ and $B_c$; it is not an additive force. The kinematic rows and coupled inertia reproduce the supplied second-order equations. This direct stiffness factorization has no division by a state. The prescribed airspeed domain is $12\le U\le15$ m/s, so the original aerodynamic expressions involving $1/U$ are defined.

[wing_dynamics.m](wing_dynamics.m) accepts one $4\times1$ structural scheduling state, one scalar airspeed, and the fixed-field parameter structure; it returns one $A_c$, $B_c$, empty $B_{d,c}$, and $M$. [wing_airspeed.m](wing_airspeed.m) returns one prescribed $U(t)$. For dynamics page $j=1,\ldots,N$, use $t_j=t_{\mathrm{now}}+(j-1)T_s$. At initialization, all pages are identical, so the script supplies one page. An online caller assembling a varying airspeed forecast must provide full $4\times4\times N$ and $4\times1\times N$ coefficient arrays, with page $j$ evaluated from the same $(\hat h_j,\hat\alpha_j,U_j)$. The constant mass matrix can remain one $4\times4$ page.

## Objectives and bounds

| Ingredient | Configured condition | Stages |
| --- | --- | --- |
| Full-state tracking | $y=x$, $r=0$, $Q_e=\operatorname{diag}(20000,500,20,10)$ | Predicted states $1,\ldots,N$, including terminal state |
| Flap effort | $R_u=2$ | Inputs $0,\ldots,N-1$ |
| Flap increments | $R_{\Delta u}=20$, $\Delta\beta_0=\beta_0-\beta_{-1}$ | Inputs $0,\ldots,N-1$ |
| Flap travel | $-\pi/18\le\beta_k\le\pi/18$ rad, hard | Inputs $0,\ldots,N-1$ |
| Motion envelope | $[-0.03,-\pi/12]^\top\le[h,\alpha]^\top\le[0.03,\pi/12]^\top$, soft | Predicted states $1,\ldots,N$ |

Each quadratic component uses $w_i/s_i^2$ with $s_i=1$ in its quantity's unit; $w_i$ sets its current relative priority. Thus the tracking coefficients have units $[\mathrm{m}^{-2},\mathrm{rad}^{-2},(\mathrm{m/s})^{-2},(\mathrm{rad/s})^{-2}]$ in the stage cost, $R_u$ has $\mathrm{rad}^{-2}$, and $R_{\Delta u}$ has $(\mathrm{rad/sample})^{-2}$. All matrices are positive semidefinite. The flap increment penalty is for a change per sample, not angular velocity. The weights emphasize motion suppression over flap effort, subject to later closed-loop tuning.

The configured output is the CHRONOS default full-state output: $C=I_4$, with $D=0_{4\times1}$ and absent $D_d$ of size $4\times0$. No separate output model is registered. The affine motion signal from [wing_motion_envelope.m](wing_motion_envelope.m) is $h_k^{\mathrm{env}}=C_hx_k+D_h\beta_k+D_{xu,h}\beta_{k-1}+D_{dh}d_{h,k}$, with the complete coefficients

$$
C_h=\begin{bmatrix}1&0&0&0\\0&1&0&0\end{bmatrix},\qquad
D_h=0_{2\times1},\qquad D_{xu,h}=0_{2\times1},\qquad
D_{dh}=0_{2\times0},\qquad h_k^{\mathrm{env}}=\begin{bmatrix}h_k\\\alpha_k\end{bmatrix}.
$$

Plunge and pitch are desired performance envelopes, not certified structural limits. The implemented condition is a soft bound on the predicted sampled $h$ and $\alpha$. With zero slack, its satisfaction establishes that those sampled predictions lie inside the stated envelope; it does not establish a continuous-time envelope between samples or guarantee that the nonlinear plant follows the frozen LPV prediction. Lower and upper violation penalties are $[5000,500]^\top$ in cost per m and cost per rad, respectively. Both exceed the builder's effective default $\min(50,\lambda_{\max}(Q_e))=50$. Violations remain possible; increasing the associated slack cost discourages them further.

There is no separate terminal-state ingredient. The full-state tracking weight also applies at stage $N$, pursuing the zero target. The commented terminal call in the script is available only after choosing a suitable positive definite $P$; its `true` argument would reuse the full-state tracking reference.

## Discretization and control authority

CHRONOS uses the Tustin continuous-model initializer with $T_s=0.01$ s and the supplied $M$, so each frozen stage satisfies

$$
(M-\tfrac{T_s}{2}A_c)x_{k+1}=(M+\tfrac{T_s}{2}A_c)x_k+T_sB_c\beta_k.
$$

The structural inertia determinant is about $0.682798\,\mathrm{kg^2m^2}$, hence $M$ is invertible. A numerical pole check used $F=M^{-1}A_c$ at the initial structural schedule $(-0.01\,\mathrm m,\pi/18\,\mathrm{rad})$ and at the zero target, each at $U=12,13.5,15$ m/s. At the initial schedule with $U=12$ m/s, the $-0.405\pm20.572i$ rad/s damped mode has exact sampled magnitude $0.99596$, while forward Euler gives $1.01697$: artificial growth. Over the 1 s horizon, the forward-Euler to exact amplitude ratio for that mode is about $8.07$. Tustin gives magnitude $0.99600$, a 1 s amplitude ratio of about $1.004$, and frequency $20.500$ versus $20.572$ rad/s. Across the other checked points, Tustin's 1 s amplitude ratio is about $0.995$ to $1.017$, with frequency error below $0.04$ rad/s except the initial high-frequency mode ($0.072$ rad/s). The target at $U=13.5$ and 15 m/s has a genuine growing open-loop mode; Tustin retains that growth. This check motivates Tustin at the specified sample interval.

The frozen continuous pair $(F,G)=(M^{-1}A_c,M^{-1}B_c)$ has numerical controllability rank four at all six points above. Column-scaled Gaussian elimination on $[G,FG,F^2G,F^3G]$ gives a smallest pivot of about $6.5\times10^{-4}$ across those checks, above a $10^{-8}$ scaled pivot threshold. Tustin preserves the rank at those nonsingular stages; the initial 100-step frozen horizon is therefore reachable from its single flap channel. Flap lift and moment both enter the acceleration rows, which propagate through the kinematic rows to all four tracked states and the motion envelope. These are nominal checks, not a proof for every structural state or every future varying schedule. At $U=0$ the aerodynamic flap authority vanishes, outside the prescribed range.

## Online inputs

At each 0.01 s control instant, provide the current measured $4\times1$ state and the $1\times1$ flap deflection actually applied at the preceding sample. Retain the returned `mpc` from every update and solve. Supply a zero $4\times1$ `r_in` to `mpc_solve` for full-state regulation; it is repeated through the horizon and used at the terminal tracking stage. An empty `r_in` retains the stored reference, so use explicit zeros when resetting a nonzero target. `xN_ref_in` is empty because no separate terminal ingredient is active. `d_in`, `dz_in`, and `dh_in` are empty because no corresponding known-input channels are configured; supplying explicit zeros to nonexistent channels is unnecessary.

The airspeed forecast changes the dynamics matrices, not a solve-time known input. Evaluate $U(t_{\mathrm{now}}+(j-1)T_s)$ for each stage $j=1,\ldots,100$. Freeze the measured $h$ and $\alpha$ across that solve; if a later online design uses predicted structural schedules, evaluate each page from its own matching structural values. Update the dynamics with the full continuous $A_c$ and $B_c$ pages, empty $B_{d,c}$, $T_s$, and constant $M$ through `update_mpc_dyn_continuous_tustin` before solving. The motion-signal coefficients and bounds are constant, so they need no forecast update. Apply only the first optimized flap command, then use its actual applied value as the next `u_prev`.

## Verification and limitations

Static checks matched every model row with the supplied lift, pitching moment, damping, and nonlinear restoring terms, including the negative lift sign and direct flap moment sign. The matching-schedule equation reproduces $M\dot x$; a nonzero flap and nonzero velocities expose the aerodynamic input and damping terms. The envelope selector returns exactly $[h,\alpha]^\top$. Dimensions, CHRONOS stage origins, optional-channel activation, hard flap bounds, and the full-state terminal tracking page were checked against the API and MATLAB source help. The airspeed schedule is known, but no closed-loop simulation or MATLAB execution was requested or performed.

The requested 12 s evaluation metrics are pending: peak $|h|$ (m), peak $|\alpha|$ (rad), residual oscillation after 6 s (m and rad), time outside each envelope (s), maximum $|\beta|$ (rad), and total command variation $\sum_k|\Delta\beta_k|$ (rad). Their values require closed-loop plant simulation. Soft motion limits can be exceeded, and a frozen structural schedule can mispredict large nonlinear excursions. This configuration makes no recovery-time or stability guarantee.
