# F-16 longitudinal climb and airspeed MPC

## Scenario and assumptions

The [initialization script](f16_init.m) uses the supplied local [parameters](f16_parameters.m), [aerodynamics](f16_aerodynamics.m), [dynamics](f16_dynamics.m), [trim](f16_trim.m), and [reference](f16_reference.m). It keeps the source model's constant density at 9144 m and fixed 25% chord center of gravity. Altitude is not a state or target. Stabilator and thrust commands act directly.

The user selected a 0.02 s update interval, a 30-step (0.6 s) prediction horizon, and no hard input-increment limits. The numerical cost weights below are tunable starting settings; none were specified in the problem. The maneuver lasts 40 s. The script calls `f16_trim(p)` and uses its returned state and input, including the actual last applied input. Independent arithmetic on the supplied tables gave an admissible low-angle trim near $\alpha_0=0.09694065$ rad ($5.55429^\circ$), $\delta_{e,-1}=-0.11464931$ rad ($-6.56892^\circ$), and $T_{-1}=10692.70$ N at $V_0=200$ m/s. The trim function checks its residual and stops construction if no admissible trim is found. The 0.6 s horizon is much shorter than the 5 s reference transitions and the slow airspeed mode, so its adequacy for the maneuver requires closed-loop evaluation.

## Prediction model

Use $x=[\alpha,V,q,\theta]^\top\in\mathbb R^4$ with units $[\mathrm{rad},\mathrm{m/s},\mathrm{rad/s},\mathrm{rad}]$ and $u=[\delta_e,T]^\top\in\mathbb R^2$ with units $[\mathrm{rad},\mathrm N]$. At each solve, the schedule is $\rho=(x^o,u^o)$, initially the trim pair and subsequently the measured state and last applied commands. The [one-stage coefficient function](f16_mpc_model.m) evaluates the supplied plant at this schedule and computes the exact local Jacobians inside the selected aerodynamic interpolation cell. At a table knot, it uses the derivative of the cell chosen by `f16_aerodynamics`. Its affine Taylor model remains in the original physical coordinates:

$$
\dot x=A_c(\rho)x+B_c(\rho)u+B_{d,c}(\rho)d,\qquad d=1,
\qquad B_{d,c}=f(x^o,u^o)-A_cx^o-B_cu^o.
$$

Air density is $\rho_a=0.458312441644953\,\mathrm{kg/m^3}$. To state the complete coefficients, define $P_a=\tfrac12\rho_aV^2S$, $K=P_a\bar c/I_y$, $c_\alpha=\cos\alpha$, $s_\alpha=\sin\alpha$, $\gamma=\theta-\alpha$, $N_a=C_Zc_\alpha-C_Xs_\alpha$, $X_a=C_Xc_\alpha+C_Zs_\alpha$, and

$$
F_n=P_aN_a-Ts_\alpha+mg\cos\gamma,\qquad
F_a=P_aX_a+Tc_\alpha-mg\sin\gamma.
$$

The supplied nonlinear derivative is $f(x,u)=[q+F_n/(mV),\ F_a/m,\ KC_M,\ q]^\top$.

All quantities and derivatives in the following matrices are evaluated at $\rho$:

$$
A_c=\begin{bmatrix}
F_{n,\alpha}/(mV)&F_{n,V}/(mV)-F_n/(mV^2)&1+F_{n,q}/(mV)&F_{n,\theta}/(mV)\\
F_{a,\alpha}/m&F_{a,V}/m&F_{a,q}/m&F_{a,\theta}/m\\
K C_{M,\alpha}&K(2C_M/V+C_{M,V})&K C_{M,q}&0\\
0&0&1&0
\end{bmatrix},
\quad
B_c=\begin{bmatrix}
F_{n,\delta_e}/(mV)&-s_\alpha/(mV)\\
F_{a,\delta_e}/m&c_\alpha/m\\
K C_{M,\delta_e}&0\\
0&0
\end{bmatrix}.
$$

The force derivatives, including the gravity and thrust signs, are

$$
\begin{aligned}
F_{n,\alpha}&=P_a(C_{Z,\alpha}c_\alpha-C_Zs_\alpha-C_{X,\alpha}s_\alpha-C_Xc_\alpha)-Tc_\alpha+mg\sin\gamma,\\
F_{n,V}&=2P_aN_a/V+P_a(C_{Z,V}c_\alpha-C_{X,V}s_\alpha),\\
F_{n,q}&=P_a(C_{Z,q}c_\alpha-C_{X,q}s_\alpha),&F_{n,\theta}&=-mg\sin\gamma,\\
F_{n,\delta_e}&=P_a(C_{Z,\delta_e}c_\alpha-C_{X,\delta_e}s_\alpha),\\
F_{a,\alpha}&=P_a(C_{X,\alpha}c_\alpha-C_Xs_\alpha+C_{Z,\alpha}s_\alpha+C_Zc_\alpha)-Ts_\alpha+mg\cos\gamma,\\
F_{a,V}&=2P_aX_a/V+P_a(C_{X,V}c_\alpha+C_{Z,V}s_\alpha),\\
F_{a,q}&=P_a(C_{X,q}c_\alpha+C_{Z,q}s_\alpha),&F_{a,\theta}&=-mg\cos\gamma,\\
F_{a,\delta_e}&=P_a(C_{X,\delta_e}c_\alpha+C_{Z,\delta_e}s_\alpha).
\end{aligned}
$$

For a bilinear base table $H(\alpha,\delta_e)$ in the selected cell with degree-grid widths $\Delta a,\Delta e$ and interpolation fractions $w_a,w_e$, its derivatives used above are

$$
H_{,\alpha}=\frac{180/\pi}{\Delta a}\big[(1-w_e)(H_{i+1,j}-H_{i,j})+w_e(H_{i+1,j+1}-H_{i,j+1})\big],
$$

$$
H_{,\delta_e}=\frac{180/\pi}{\Delta e}\big[(1-w_a)(H_{i,j+1}-H_{i,j})+w_a(H_{i+1,j+1}-H_{i+1,j})\big].
$$

Let $D_r=(1-w_a)D_{r,i}+w_aD_{r,i+1}$ and $D_{r,\alpha}=(D_{r,i+1}-D_{r,i})(180/\pi)/\Delta a$ be the interpolated row $r$ of the supplied `p.D` table and its within-cell slope, $\hat q=\bar cq/(2V)$, and $\kappa=0.35-p.cg=0.10$. Then the remaining coefficient derivatives are completely determined by

$$
\begin{aligned}
C_{X,\alpha}&=C_{X0,\alpha}+\hat qD_{1,\alpha},&
C_{Z,\alpha}&=C_{Z0,\alpha}+\hat qD_{2,\alpha},\\
C_{M,\alpha}&=C_{M0,\alpha}+D_{3,\alpha}+\hat qD_{4,\alpha}+\kappa C_{Z,\alpha},\\
C_{X,\delta_e}&=C_{X0,\delta_e},&
C_{Z,\delta_e}&=C_{Z0,\delta_e},&
C_{M,\delta_e}&=C_{M0,\delta_e}+\kappa C_{Z,\delta_e},\\
C_{X,q}&=\frac{\bar c}{2V}D_1,&
C_{Z,q}&=\frac{\bar c}{2V}D_2,&
C_{M,q}&=\frac{\bar c}{2V}(D_4+\kappa D_2),\\
C_{X,V}&=-\frac qV C_{X,q},&
C_{Z,V}&=-\frac qV C_{Z,q},&
C_{M,V}&=-\frac qV C_{M,q}.
\end{aligned}
$$

The complete affine offset is the $4\times1$ column $B_{d,c}=[f_1^o-(A_cx^o+B_cu^o)_1,\ f_2^o-(A_cx^o+B_cu^o)_2,\ f_3^o-(A_cx^o+B_cu^o)_3,\ 0]^\top$. Its first three entries are generally nonzero even at trim; the fourth is zero because $\dot\theta=q$ is exactly linear. Passing $d=1$ preserves equality with the nonlinear derivative at the schedule. The approximation is first order near that point; its aero derivatives change at table-cell boundaries. No table extrapolation is used. The model is defined only for $V>0$, $-20^\circ\le\alpha\le90^\circ$, and $-25^\circ\le\delta_e\le25^\circ$.

At initialization one coefficient page suffices because the operating schedule is frozen. During online use, if an explicit stage-varying operating schedule is later supplied, page $j$ must use one matching $(x_j^o,u_j^o)$ for its $A_c$, $B_c$, and $B_{d,c}$, with page $j$ describing dynamics from state stage $j-1$ to $j$. The reference profile does not schedule the dynamics.

## Objectives and bounds

The configured output is $y=[\gamma,V,q]^\top$, with complete output coefficients

$$
C=\begin{bmatrix}-1&0&0&1\\0&1&0&0\\0&0&1&0\end{bmatrix},\qquad
D=0_{3\times2},\qquad D_d=0_{3\times1}.
$$

The target is $r=[\gamma_{\rm ref},V_{\rm ref},0]^\top$ from the supplied reference function. This tracks flight-path angle and speed while damping pitch rate, without assigning a zero target to $\alpha$ or $\theta$. The all-one per-component scales are placeholders in physical units; weights have the inverse-square units of their respective signals.

| Ingredient | Starting setting | Stages |
| --- | --- | --- |
| Output tracking | $Q_e=\operatorname{diag}(10000,1,100)$ for $[\gamma,V,q]$ | Predicted states $1,\ldots,N$, including terminal state |
| Control effort | $R_u=\operatorname{diag}(5,4\times10^{-10})$ for $[\delta_e,T]$ | Inputs $0,\ldots,N-1$ |
| Lower-thrust preference | $r_u=[0,2\times10^{-5}]^\top$, linear cost per N | Inputs $0,\ldots,N-1$ |
| Command variation | $R_{\Delta u}=\operatorname{diag}(500,10^{-7})$ for $[\Delta\delta_e,\Delta T]$ per sample | Inputs $0,\ldots,N-1$ |
| Hard commands | $-5\pi/36\le\delta_e\le5\pi/36$ rad; $0\le T\le50000$ N | Inputs $0,\ldots,N-1$ |
| Desired state envelopes | $-\pi/36\le\alpha\le\pi/12$ rad; $170\le V\le220$ m/s; $-\pi/18\le q\le\pi/18$ rad/s | Predicted states $1,\ldots,N$ |

The three specified state bounds are more than half of the four state components, so the script uses CHRONOS's state-constraint initializer. Its required fourth entries are invented broad finite bounds $-\pi\le\theta\le\pi$ rad, each with a low $0.1$ cost/rad violation penalty. These do not represent a requested pitch-attitude envelope. The specified $\alpha,V,q$ sides receive linear soft-slack penalties $[500,100,500]$ in cost/rad, cost/(m/s), and cost/(rad/s), respectively. Every specified penalty exceeds the builder's effective default $\min(50,\lambda_{\max}(Q_e))=50$. The physical requirements are the stated sampled envelopes; with zero slack, the predicted states satisfy them at stages $1,\ldots,N$. Finite penalties still allow excursions and do not certify the continuous plant or motion between samples. Increasing an associated slack cost penalizes its violations more strongly.

No hard increment bound or separate terminal ingredient is configured. The final tracking weight acts on $\gamma,V,q$ at stage $N$; $\alpha$ and $\theta$ remain free except for the state bounds. Stabilator deflection stays inside the supplied interpolation grid through its hard command bound. The soft $\alpha$ bound alone does not guarantee that measured plant states always remain in the wider aerodynamic table domain.

## Discretization and control authority

The selected forward-Euler initializer uses $T_s=0.02$ s and $A_k=I_4+T_sA_c$, $B_k=T_sB_c$, $B_{d,k}=T_sB_{d,c}$ for the frozen initial schedule. A static numerical pole check compared $1+T_s\lambda$ with the exact frozen pole map $e^{T_s\lambda}$ at trim, a representative climb point $(\alpha,V,q,\theta)=(\alpha_{\rm trim},200,0,\alpha_{\rm trim}+\pi/60)$, and a representative level-off point $(\alpha_{\rm trim},190,0,\alpha_{\rm trim})$, using the trim inputs for these comparisons. At trim the short-period poles are approximately $-0.725\pm1.975i$ s$^{-1}$: exact discrete magnitude $0.985605$ versus Euler $0.986291$. Their amplitude differs by about 2.1% over the 0.6 s prediction horizon, and their oscillation frequency by about $0.028$ rad/s. The climb and level-off checks gave about 2.1% and 1.9% amplitude differences over that same span, without artificial instability. The slow-mode differences were negligible at this interval. Forward Euler is therefore the starting discretization; these are local checks, not a global accuracy claim.

The local continuous pair $(A_c,B_c)$ has numerical controllability rank four at the trim point and at representative climb and 190 m/s points. At trim, column-scaled elimination of $[B_c,A_cB_c,A_c^2B_c,A_c^3B_c]$ gives its smallest pivot about $0.0154$ against a $10^{-8}$ scaled pivot threshold. Forward Euler preserves frozen-pair controllability for nonzero $T_s$, so the 30-step initial frozen horizon is reachable. Stabilator acts through aerodynamic force and pitch moment, thrust through axial and normal force, and both inputs can influence the tracked $\gamma,V,q$ after state propagation. Full rank does not establish good control conditioning, enough command authority under hard limits, or performance with the chosen short horizon. The claim applies only to the checked interpolation cells and operating points; outside the aerodynamic table or at nonpositive airspeed the model function rejects evaluation.

## Online inputs

At each 0.02 s sample, supply measured or estimated $x_{\rm prev}\in\mathbb R^{4\times1}$ and the two commands actually applied at the previous sample $u_{\rm prev}\in\mathbb R^{2\times1}$. Evaluate [f16_mpc_model.m](f16_mpc_model.m) at that pair and pass its complete $A_c$, $B_c$, and $B_{d,c}$ to `update_mpc_dyn_continuous_forward`; retain the returned `mpc`. These matrices and the offset are one page when the operating schedule is frozen throughout the horizon. Keep the known-input channel active by passing $d_{\rm in}=1$ to `mpc_solve` at stage 0; one column repeats through all dynamics stages. An empty `d_in` retains stored values, which may be stale if changed previously. Explicit zero would remove the affine contribution and break matching-schedule equality.

Form $r_{\rm in}\in\mathbb R^{3\times N}$ with column $j=[f16\_reference(t_{\rm now}+jT_s);0]$, $j=1,\ldots,N$. These columns target predicted state stages $1,\ldots,N$; the final column supplies the terminal tracking reference. One reference column can be repeated if the target is constant. An empty `r_in` keeps the stored reference, while explicit values replace it. There is no `xN_ref_in` because no separate terminal ingredient exists, and `dz_in` and `dh_in` are empty because no custom signals use them. Retain the returned `mpc` after solving, apply only its first optimized command, and pass the actual applied command as the next `u_prev`.

## Verification and limitations

Static review checked the supplied force signs, the positive gravity sign in trim thrust, the aerodynamic grid slopes and fixed center-of-gravity correction, Taylor offset, output ordering, coefficient dimensions, and CHRONOS stage origins. Independent table arithmetic found the admissible trim quoted above; a local pole and rank calculation checked the selected discretization and nominal control paths. The script's trim call and CHRONOS functions were checked against their MATLAB source help. MATLAB execution and closed-loop simulation were not performed.

The requested evaluation results are pending: flight-path and airspeed tracking errors (rad and m/s), peak angle of attack (rad), peak pitch rate (rad/s), time and size of each desired-envelope excursion (s and the corresponding state units), stabilator and thrust saturation time (s), and total command variation (rad and N). The model is local to its scheduled interpolation cell and may lose accuracy after large state or command changes. Soft state envelopes allow temporary violations, and no closed-loop recovery or stability guarantee has been established.
