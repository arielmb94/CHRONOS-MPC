# Planar unicycle MPC

## Scenario and assumptions

[Run the initialization script](unicycle_init.m) from MATLAB. The point vehicle starts at $(-10,-10)$ m with heading zero and last applied command $(0.5,0)$ in m/s and rad/s. The position target is $(10,10)$ m. Tunable starting values are $T_s=0.1$ s and $N=30$ (3 s). No actuator bounds, waypoints, footprint, or extra clearance were specified.

## Prediction model

The [one-stage dynamics function](unicycle_dynamics.m) takes the state $x=(p_x,p_y,\theta)^T$ (m, m, rad) and control $u=(v,\omega)^T$ (m/s, rad/s). With scheduled heading $t$, speed $b$, $c=\cos t$ and $s=\sin t$, its first-order Taylor model is $\dot x=A_c x+B_c u+B_{d,c}d$, with

$$
A_c=\begin{bmatrix}0&0&-bs\\0&0&bc\\0&0&0\end{bmatrix},\quad
B_c=\begin{bmatrix}c&0\\s&0\\0&1\end{bmatrix},\quad
B_{d,c}=\begin{bmatrix}1&0\\0&1\\0&0\end{bmatrix},\quad
d=\begin{bmatrix}bst\\-bct\end{bmatrix}.
$$

At the schedule, the heading terms cancel the offset, yielding $(bc,bs,\omega)^T$. The velocity and heading derivatives of the position rate are $(c,s)^T$ and $b(-s,c)^T$, respectively. The initializer freezes one schedule across the horizon.

## Objectives and bounds

| Ingredient | Configuration |
| --- | --- |
| Position tracking | $y=Cx$, with $C=[1,0,0;\;0,1,0]$ in MATLAB row notation. Both direct terms are zero $2\times2$ matrices. Unit weights apply at predicted samples 1 through $N$, leaving terminal heading free. |
| Input effort | A tunable diagonal weight of 0.1 on each command at samples 0 through $N-1$ regularizes speed and turn rate. Position and control scales start at one in their respective units. |
| Circular obstacle | At a nonzero scheduled position $a$, the [obstacle function](unicycle_obstacle.m) returns $C_h=[a_x,a_y,0]/\Vert a\Vert$. The signal is $h_k=C_hx_k$ in metres. Both current and previous control coefficients are zero $1\times2$ rows. There is no dedicated known input or offset. |

The implemented lower bound is $h_k\ge2$ m at samples 1 through $N$. With zero slack, $\Vert p_k\Vert\ge h_k\ge2$ m. Equality permits contact with the circle. Strict separation throughout continuous motion remains unverified. CHRONOS softens this bound with a linear penalty of $10^6$ cost units/m (effective default at most 1). Increasing the penalty discourages violations.

## Discretization and control authority

Since $A_c^2=0$, all continuous poles are zero for every speed and heading. Forward Euler and the exact frozen pole map both give three unit poles, including over 30 samples at 0.1 s, at the initial state and at any target heading or speed. Euler omits the exact within-step steering displacement proportional to $T_s^2 A_c B_c/2$.

The two columns of $B_c$ span longitudinal translation and heading. Applying $A_c$ to the heading column adds lateral translation $b(-s,c,0)^T$. The continuous controllability rank is three for nonzero speed, including the initial 0.5 m/s, and two at rest. The discrete pair $(I+T_s A_c,T_s B_c)$ has the same rank for positive sample time. Steering first affects predicted position after two steps.

## Online inputs

For each solve supply the measured $3\times1$ state and the actual previous $2\times1$ control. Refresh the continuous dynamics with all three coefficient matrices and update the custom constraint normal from the measured position for a frozen solve. Pass the matching $2\times1$ offset (m/s) as d_in from stage 0 and the script's $2\times1$ target as r_in for predicted positions from stage 1. Single columns repeat. Empty forecasts and references retain stored values, while explicit zeros set them to zero. Leave xN_ref_in, dz_in and dh_in empty. Terminal position uses the final tracking reference. Retain the returned mpc for the next sample.

## Verification and limitations

Static checks covered model derivatives, matrix dimensions, pole and rank identities, and the obstacle projection. Initially the projection is $10\sqrt2$ m. The target projects to $-10\sqrt2$ m, so the initial frozen half-plane excludes it. Re-evaluating the normal online allows the half-plane to rotate, but the local approximation supplies no global route or guarantee of arrival. MATLAB execution, final position error, and minimum continuous obstacle distance remain unverified.
