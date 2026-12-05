# Nonlinear MPC in CHRONOS

This chapter assumes you have defined your MPC problem, expressed your models
in LPV form, and built the controller. The User Guide introduces the online
calls for updating model data and computing a control action in
[Solving and updating the MPC](../user-guide/solving-and-updating-the-mpc.md).

Here you will use those calls to implement three nonlinear MPC (NMPC)
strategies. Each starts with the same two steps. Update the model, then solve. The choice is how to estimate the varying parameters at each step
of the horizon and when to update them again before applying a control action.

The parameter values form a *schedule*, with one column per prediction
step. CHRONOS holds the schedule fixed during each solve. The three methods
below show how to build it from a measurement, use predictions from the
previous sample, or refine it using a new solution at the same sample.

| Method | Where do the model coefficients come from? | Solves per sample |
| --- | --- | --- |
| {ref}`Frozen LPV <nmpc-frozen-lpv>` | The current measurement, used across the horizon | One |
| {ref}`LPV-RTI <nmpc-lpv-rti>` | The current measurement and a forecast for the steps ahead | One |
| {ref}`LPV-SQP <nmpc-lpv-sqp>` | A starting schedule, then updated predictions from the same sample | Up to a chosen limit |

To implement one of these strategies for your own controller, you can use the provided `chronos-online` skill to generate the model scheduling, update, and solve code.
See [Agent-assisted development](../user-guide/agent-assisted-development.md).

For online MATLAB examples of all three methods, see {ref}`Putting it in practice <nmpc-putting-it-in-practice>`.

(nmpc-frozen-lpv)=
## Frozen LPV

Frozen LPV is the simplest way to start. Compute the model coefficients
at the measured operating point and pass one set of matrices to the
online update functions. CHRONOS repeats those matrices across the horizon.
The predicted states and inputs can still change at every step.

**At each sample**

```text
measurement ← read the current state
matrices ← evaluate the model at the measured operating point
Update CHRONOS with this one set of matrices
solution ← solve from the current measurement
Apply the first control action from solution
```

(nmpc-lpv-rti)=
## LPV-RTI

With LPV real-time iteration (LPV-RTI), the last solve gives you a forecast
almost for free. It already predicted where the plant would go under the
planned inputs. Use that forecast to compute a different model for each
step ahead. This is a good balance when the operating point changes over
the horizon and you have time for one solve per sample.

Start by lining up the predicted states with the new measurement. At the
previous sample, column 1 of `mpc.x` predicted the state one step ahead.
That time has now arrived, so use the measured state for the first column
of the schedule. For the remaining steps, use columns 2 through $N$ of the previous
solution's `mpc.x`.

The scheduling parameter can be a predicted state or input, or a quantity
you calculate from them. The latter is common in a *quasi-LPV* model.
You can also include an external forecast for any parameter whose future values
are available. Match each value to the time it describes. In particular,
the first column of `mpc.u` is the action from the start of the last solve.
Its second column is the planned input for the start of the new sample.
If the input forecast runs out, you can hold its last value.

If you supply fewer than $N$ sets of dynamics matrices, CHRONOS repeats
the last set for the remaining steps.

**At each sample**

```text
measurement ← read the current state
Align the previous solution's predictions with the new sample
schedule ← combine measurement, aligned predictions, and any forecast

FOR each supplied column i of schedule
    matrices[i] ← evaluate the model at schedule[i]

Update CHRONOS with the sequence of matrices
solution ← solve from the current measurement
Apply the first control action and save solution for the next sample
```

(nmpc-lpv-sqp)=
## LPV-SQP

What if the new solution predicts a different path from the one you used
to build the model? With LPV-SQP, you can use that new path to update the
model and solve again **before applying an action**. Of the three methods,
this gives you the most opportunity to improve prediction accuracy. Each
extra solve costs time, so choose how many solves fit within one sample.

For the first solve, use either a frozen schedule or the LPV-RTI schedule
from the previous sample. After that solve, the clock has **not** advanced.
The measurement still belongs at the start of the horizon, and column 1
of the newly returned `mpc.x` now predicts the *next* state. For an
$N$-step dynamics schedule based on state, the two cases are:

| When was the trajectory computed? | First column of the schedule | Remaining columns |
| --- | --- | --- |
| At the previous sample | Current measurement | Previous `mpc.x`, columns 2 through $N$ |
| At this sample | Same measurement | Latest `mpc.x`, columns 1 through $N-1$ |

To decide whether another solve is worthwhile, compare the schedule $P$
used for the last solve with the schedule $P^+$ built from its predictions.
Use the largest absolute change over all parameters $i$ and steps $j$:

$$
\delta = \max_{i,j} |P^+_{i,j}-P_{i,j}|.
$$

This is the infinity norm of the schedule difference written as one long
vector. If $\delta$ is within tolerance, every parameter in every column
has changed by at most that tolerance. If the parameters use different
units, scale their changes before comparing them with a single tolerance.

Choose a limit of at least one solve. Keep the measurement, last applied
input, and external forecasts fixed throughout the loop.

**At each sample**

```text
measurement ← read the current state
P ← build a frozen or LPV-RTI schedule for this sample

FOR iteration = 1 to the solve limit
    Update CHRONOS with the model matrices evaluated along P
    solution ← solve from the current measurement
    P_next ← rebuild the schedule from measurement and solution
    change ← largest absolute difference between P_next and P
    IF change ≤ tolerance
        BREAK
    P ← P_next

Apply the first control action from the latest solution
Save that solution for the next sample
```

(nmpc-putting-it-in-practice)=
## Putting it in practice

Use the controller from [Your first controller](../user-guide/your-first-controller.md).
At the start of a sample, `x_prev` holds the two measured heights,
`u_prev` is the last applied inlet flow, and `r_in` is the filtered
target for tank 2. Choose one of the three blocks below for the model
update and solve inside that example's simulation loop.

All three blocks use the same MATLAB helper. Give it the two positive
tank heights at the start of one prediction step. It returns the
$2 \times 2$ continuous state matrix for that step. Place it at the end of your script.

```matlab
function A = tank_state_matrices(h, g, Ab)
    h1 = h(1);
    h2 = h(2);
    a1 = sqrt(2*g*h1)/(Ab*h1);
    a2 = sqrt(2*g*h2)/(Ab*h2);
    A = [-a1, 0; a1, -a2];
end
```

Only the state matrix changes with height. In each block, pass the
constant inlet matrix `B_continuous` along with it. The forward Euler
updater uses `Ts` to discretize the model. The empty known-input
coefficient matches the two-tank controller.

### Frozen LPV

Pass the measured heights as a single column. One matrix covers every
step, even if the solve predicts that tank 2 will fill up.

```matlab
A = tank_state_matrices(x_prev, g, Ab);
mpc = update_mpc_dyn_continuous_forward(mpc, A, B_continuous, [], Ts);
[u_k, mpc] = mpc_solve(mpc, x_prev, u_prev, r_in, [], [], [], []);
```

### LPV-RTI

Start with the measured heights, then append columns 2 through $N$ of
the previous solution's `mpc.x` to get the levels for the steps ahead.
Each column `heights(:,i)` supplies the two levels for step `i`.
Store the resulting matrix on the matching page, `A(:,:,i)`.

```matlab
heights = [x_prev, mpc.x(:,2:mpc.N)];
A = zeros(2, 2, mpc.N);
for i = 1:mpc.N
    A(:,:,i) = tank_state_matrices(heights(:,i), g, Ab);
end

mpc = update_mpc_dyn_continuous_forward(mpc, A, B_continuous, [], Ts);

[u_k, mpc] = mpc_solve(mpc, x_prev, u_prev, r_in, [], [], [], []);
```

### LPV-SQP

Start with the same choice as LPV-RTI. For the frozen start, write the
measured heights into all $N$ columns so the two schedules have matching
columns for the tolerance check. Here we allow up to three solves and
use a height tolerance of $0.001$ as an example.

```matlab
max_solves = 3;
height_tol = 0.001;

heights = [x_prev, mpc.x(:,2:end)];

A = zeros(2, 2, mpc.N);
for iter = 1:max_solves
    for i = 1:mpc.N
        A(:,:,i) = tank_state_matrices(heights(:,i), g, Ab);
    end

    mpc = update_mpc_dyn_continuous_forward(mpc, A, B_continuous, [], Ts);
    
    [u_k, mpc] = mpc_solve(mpc, x_prev, u_prev, r_in, [], [], [], []);

    next_heights = [x_prev, mpc.x(:,1:end-1)];
    if max(abs(next_heights(:) - heights(:))) <= height_tol
        break
    end
    heights = next_heights;
end
```

After the chosen block finishes, apply `u_k` to the plant for one sample,
save it as `u_prev`, and keep the returned `mpc`. With LPV-SQP, only
the final flow reaches the tanks. All earlier flows at that sample were
trial actions used to refine the prediction.
