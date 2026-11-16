---
name: chronos-config
description: "Translate control problem definitions into CHRONOS MPC initialization scripts, reusable model and signal coefficient functions, and concise config.md reports. Use when configuring or revising prediction dynamics, objectives, constraints, scheduling, and online data for a CHRONOS controller."
---

# CHRONOS configuration

Generate a MATLAB controller definition from the user's physical control
problem. Deliver an initialization script, callable coefficient functions
shared by initialization and online operation, and a concise `config.md`.
Adapt existing artifacts when revising a configuration. Preserve the user's
chosen scope, modeling preferences, and execution permissions.

## 1. Read the problem and the CHRONOS interfaces

Locate the CHRONOS repository and follow its applicable `AGENTS.md` files.
Read the problem definition and these documents relative to the repository,
using their current equivalents if paths have moved.

- `docs/user-guide/chronos-overview.md`
- `docs/user-guide/from-nonlinear-problems-to-lpv-mpc.md`
- `docs/user-guide/configuring-the-mpc-controller.md`
- `docs/api/init/index.md`

Consult `docs/user-guide/solving-and-updating-the-mpc.md` for the online
interface. Use the public guides and MATLAB function help for the API calls
you use. If they disagree on behavior that affects the configuration,
surface the discrepancy and ask before relying on either interpretation.
Treat examples as illustrations. Exclude `solver/`, `*.mlx`, and `*.asv`
from file listings, searches, and inspection.

Extract the following from the problem before choosing a formulation.

| Item | Information to establish |
| --- | --- |
| Physical model | Equations, parameter values, units, signs, coordinates, and operating domain |
| State and actuation | State order, control order, measurements or estimates, and actuator behavior |
| Scenario | Initial state, previous applied input, sampling interval, target, and imposed operating changes |
| Objectives | Tracked quantities, effort, increments, custom performance signals, and terminal goals |
| Limits | Lower and upper bounds, required enforcement, permitted relaxation, and slack priorities |
| Scheduling and forecasts | Measured parameters, available future profiles, and predicted quantities used to evaluate coefficients |

Ask concise, bundled questions about material omissions, ambiguities, or
unsupported requirements. Continue independent modeling while waiting.
Offer explicit tunable starting choices for an unspecified horizon or
weights when reasonable. Record chosen defaults and their units. Reuse
choices already authorized in the conversation and adapt them to the
current problem's dynamics and objective.

## 2. Translate the dynamics

Express the prediction model in a supported continuous or discrete form,

$$
M(\rho)\dot x=A_c(\rho)x+B_c(\rho)u+B_{dc}(\rho)d,
\qquad
x_{k+1}=A_kx_k+B_ku_k+B_{d,k}d_k.
$$

Preserve the specified state and input ordering, units, force signs, and
coordinates. For second-order equations, include the kinematic rows in the
first-order model and embed the physical inertia in the corresponding
mass-matrix block. Pass an invertible mass matrix to a supported continuous
initializer when appropriate. When the mass matrix is the identity, omit the
optional `M` argument or pass `[]` by default; do not define an explicit
identity matrix solely for the API. Use CHRONOS's discretization and solve
interfaces instead of forming a matrix inverse in generated code.

Prefer direct factorization when it represents the nonlinear terms and
preserves the control influence required by the task. Where necessary,
consider another exact embedding or a selective or full local Taylor
expansion. Respect an explicit user choice and explain its material
implications. A first-order expansion of a product involving state and
control must produce coefficients linear in the decision variables.

Represent affine terms through the known-input channel. Preserve offsets
from a Taylor expansion so the original coordinates remain valid. State
which quantities populate `d` and which merely schedule the matrices.
An externally prescribed parameter can affect the coefficients without
requiring a separate additive disturbance channel.

Use a frozen schedule for initialization and the initial solve by default.
Evaluate related coefficients and offsets once from the user-provided
`x_prev`, `u_prev` (the last applied input), and any required external
scheduling values. Ask for missing initial values. Vary only quantities
for which the user explicitly supplies or specifies a profile. Compute each
stage's coefficients and affine offset from the same scheduling values and
align their pages and columns to that stage. Hold the scheduled data fixed
during each solve. Distinguish equality at a matching schedule from accuracy
along a frozen horizon.

Document the operating point and domain where approximations and any
divisions are defined.

Use Forward Euler as the default candidate for a continuous-time model.
Always check the poles of the configured discrete model at the specified
sample interval against the exact frozen-model pole map $z=e^{T_s\lambda}$.
For scheduled models, check the initial schedule, the target when defined,
and representative points across any prescribed operating range or
forecast. Check whether discretization creates artificial growth, masks
a real instability, or materially changes modal damping or oscillation
frequency over the prediction horizon.

If the default materially distorts a relevant mode, compare supported
alternatives. Backward Euler can overdamp an oscillation or mask a weak
instability. Consider Tustin when preserving oscillation and damping
behavior matters. Respect an explicitly requested method and explain any
material distortion it introduces. Document the chosen method, the
operating points checked, and the findings. Use algebraic checks when
runtime validation is outside the task scope.

## 3. Check controllability

Start with the translated dynamics. After mapping objectives and constraints,
check the control paths for the signals they use.

For a frozen continuous mass-matrix model, examine the explicit pair
$\bar A=M^{-1}A_c$, $\bar B=M^{-1}B_c$ algebraically. Check the rank of
$[\bar B,\bar A\bar B,\ldots,\bar A^{n_x-1}\bar B]$ and the conditions
under which that rank holds. Check the discrete pair after discretization.
For a varying horizon, assess reachability using the ordered transition
products. Frozen controllability and horizon reachability are distinct
claims and require their own justification.

Trace how each optimized input can affect the tracked and constrained
signals during one solve. Freezing a state-dependent input matrix can
remove a control path that exists in the nonlinear plant. A varying
schedule can yield full horizon rank while an optimized input remains
decoupled from a particular objective. Assess both properties.

Identify zero-speed or zero-authority conditions, singular inertia,
parameter-dependent rank loss, and the operating points actually checked.
Assess stabilizability when full controllability is unnecessary for the
requested regulation problem. Use analytical reasoning or permitted
algebraic evaluation and distinguish a nominal result from a domain-wide
proof.

If translation loses a required control path, investigate another
factorization or a local approximation before proceeding. Explain a
material formulation choice to the user when their direction is needed.
When the user explicitly accepts a limited formulation, implement it and
describe its consequences in the configuration report.

## 4. Map objectives and constraints

Choose only ingredients justified by the requested behavior.

| Requirement | Relevant initialization API |
| --- | --- |
| Track an output or affine combination | `init_mpc_output`, `init_mpc_Tracking_cost` |
| Penalize input effort or a linear input cost | `init_mpc_Control_cost` |
| Penalize successive input increments | `init_mpc_ControlRate_cost` |
| Penalize a custom affine signal | `init_mpc_Custom_cost` |
| Add a full-state terminal objective | `init_mpc_ter_ingredients` or `init_mpc_ter_ingredients_dlqr` |
| Bound states, controls, increments, or outputs | Corresponding state, control, control-rate, or output constraint initializer |
| Bound a selected or custom affine quantity | `init_mpc_custom_cnstr` |

The default output is the full state. Use an output selector for partial
tracking and a custom signal to bound selected components independently.
Custom cost and constraint signals can combine state, current input,
previous input, and their dedicated known inputs. Handle their dependence
at initial, interior, and terminal stages according to the current API.
CHRONOS minimizes its objective. To maximize a supported linear term
$w^\top z$, set the custom linear weight `qz = -w`.

For quadratic costs, write each component weight as `w_i / s_i^2`, where
`w_i` sets relative priority and `s_i` scales the quantity actually penalized.
Use a physical scale only when its meaning and value are clear from the
user's problem; do not ask for missing scales or infer a tracking-error scale
from a constraint bound alone. Otherwise, initialize the per-component scale
vector to ones, apply it squared in the weights, and add an example-specific
comment identifying the quantities that would benefit from appropriate
scaling. Do not call weights with placeholder scales normalized. Input
increment scales are per sample, starting from the last applied input. Keep
quadratic weight matrices symmetric positive semidefinite.

Keep dynamics, signals, and bounds in physical coordinates. Treat linear
slack penalties separately; their scales are not squared.

CHRONOS control and control-rate bounds are hard. State, output, and custom
bounds use penalized soft slacks. Use the CHRONOS default penalties unless
the problem explicitly requires a bound to be respected. In that case,
set a higher explicit penalty only for the affected side and components.
A finite penalty still permits violations.

When any active side uses the default for all its components, define `qv`
once in the initialization script:

    qv = []; % Default soft penalty. Pass a higher qv_min or qv_max to discourage violations.

Reuse `qv` for every applicable default argument. For a side with both
default and overridden components, supply one penalty vector and resolve
the default explicitly for its unaffected entries. If every active side
uses an explicit penalty or penalty vector, omit the empty `qv` assignment.
Document the units and priority of any override.

For nonconvex limits, identify the affine approximation, its schedule or
seed, and which implication its satisfaction provides. Describe the coverage
of sampled predictions and the physical continuous motion accurately.

Select terminal ingredients to match the target. Full-state feedback makes
full-state terminal design available, while the objective determines which
terminal components should be penalized. Preserve free terminal components.
When tracking the full state in the same order, include a commented-out
`mpc = init_mpc_ter_ingredients(mpc, P, true);` before the builder. Note that
`P` must be chosen before enabling the call and `true` enables reuse of the
tracking reference. Enable a terminal cost when the user requests one.
Use DLQR only with suitable nominal dynamics and design weights, and record
the operating point used to compute its fixed terminal matrix. A terminal
design's relation to the actual stage objective needs particular attention
when the stage cost uses input increments.

Enable `xN_ref_is_y` only when the tracking output equals the full state in
the same order. An explicit terminal target takes precedence. A final
tracking-weight page can provide a terminal objective on selected outputs.
Scope stability and performance claims to the analysis performed.

## 5. Implement shared coefficient functions and initialization

Put the coefficient calculations in separate callable MATLAB functions,
used by the initialization script and available to online callers. Prefer
one-stage functions with fixed-size inputs and outputs. Horizon callers
assemble matrix pages and signal columns in preallocated arrays. Include
state-dependent custom signal or constraint coefficients in shared
functions when they need reevaluation online.

Keep physical parameters in one clearly identified place shared by all
callers. Return the required continuous matrices, any nonidentity mass matrix,
and known input values with descriptive names. Document input ordering, dimensions,
units, output meaning, staging, and genuine domain assumptions in source
help. Preserve the repository's online and MATLAB Coder constraints.

Evaluate the initial schedule before registering ingredients. Account for
activation rules that treat entirely zero optional coefficient matrices as
absent. A fixed nonzero known-input selector with a zero initial input can
preserve a channel that will be needed online. Keep constant coefficients
and known signals structurally consistent with the intended online use.

Before calling `build_chronos_mpc`, check the assembled dynamics against
the problem equations at a matching schedule. For a continuous model,
substitute the scheduled state, input, and known inputs into the right-hand
side and verify that it equals the physical derivative multiplied by the
mass matrix, when present. For a directly specified discrete model, compare
the predicted next state with the specified update. Use representative
nonzero values when the initial condition would hide a term.

For a Taylor model, also check the first-order response to state and input
perturbations. The affine offset can make the model agree at the expansion
point even when a derivative is wrong.

For each configured output or custom signal, substitute representative
values and verify the selected quantity, signs, units, and stage. For an
affine constraint approximation, check that satisfying it with zero slack
implies the claimed physical bound. Perform these checks algebraically
when runtime validation is outside the task scope.

Follow the initialization dependency order.

1. Initialize `mpc` with `init_chronos_mpc(N)`.
2. Register discrete dynamics or a supported continuous-model conversion.
3. Define a replacement output when required.
4. Register the selected costs, terminal ingredients, and bounds.
5. Call `build_chronos_mpc` with the actual initial state, previous applied
   input, and configured optional known inputs or rollout reference.

Check the builder's positional arguments. Its current optional arguments
are `d_in`, `dh_in`, and the rollout state reference `x_ref`. Supply custom
cost known inputs through `dz_in` at solve time.

Retain the returned structure from every call. Make the example folder and
required CHRONOS functions discoverable on the MATLAB path. The builder's
optional rollout reference guides initialization when a gain is available.
Tracking references are supplied through the solve interface.

Check dimensions and stage alignment against the help for each API
argument, starting with its first column or page.

| Data | Physical stages or layout |
| --- | --- |
| Dynamics and known-input forecasts (`d_in`, `dz_in`, `dh_in`) | $k=0,\ldots,N-1$ |
| Controls and control increments | $k=0,\ldots,N-1$ |
| Predicted states | $k=1,\ldots,N$ |
| Tracking weights (`Qe`) | Pages start at $k=1$. Eligible $k=0$ rows reuse the first page. |
| Vector profiles | One column per supplied stage |
| Matrix profiles | One third-dimension page per supplied stage |

Pass one matrix page or vector column per constant quantity. Pass multiple
dynamics or signal-model coefficient pages only for an explicit stage-varying
schedule. CHRONOS repeats the last supplied stage of a short profile and
ignores excess stages. Supply full required coefficients to continuous-model
updates. The build fixes horizon length, dimensions, and enabled ingredients.

## 6. Explain the configuration and verify delivery

Use a compact ingredient table, equations, and short paragraphs in `config.md`.
Use `$...$` for inline math and `$$` on separate lines for display math.

### Mandatory analytical matrix documentation

`config.md` must show the complete analytical expressions for every configured
LPV/LTV model and affine custom signal, including zero entries and nonzero
offsets.

- Continuous dynamics: `A_c(rho)`, `B_c(rho)`, and `B_{d,c}(rho)` when
  present. For nonidentity mass, include `M(rho)` and the mass-matrix
  equation. For identity mass, use the ordinary `xdot` equation and omit all
  mention of the mass matrix.
- Discrete dynamics: `A_k`, `B_k`, and `B_{d,k}` when the controller is
  configured directly in discrete time.
- Output models: `C(rho)`, `D(rho)`, and `D_d(rho)` when an output model is
  configured.
- Custom constraint signals: `C_h(rho)`, `D_h(rho)`, `D_{xu,h}(rho)`, and
  `D_{dh}(rho)` for `h`, together with the complete expression for `h_k`.
- Custom cost signals: `C_z(rho)`, `D_z(rho)`, `D_{xu,z}(rho)`, and
  `D_{dz}(rho)` for `z`, together with the complete expression for `z_k`.

Alongside the matrices, define the ordering, dimensions, and units of states,
controls, and known inputs. Give the scheduling variables and stage alignment.
For an absent coefficient, show a correctly sized zero matrix or state its
omission and dimensions. When coefficients vary across the horizon, show
their indexed expressions and how each `rho_k` or forecast column or page
is obtained.

Also include the following items in `config.md`.

- Initial conditions, sample time, horizon, tuning assumptions, and modeling
  decisions.
- Problem requirements mapped to CHRONOS objectives, outputs, and bounds.
- Controllability findings, their conditions, and any control-path limitations.
- Shared function names, inputs, outputs, and stage alignment.
- Required online measurements, actual previous input, references, forecasts,
  and coefficients to refresh, including their shapes and time origins.

Use prose and tables for online operations. Include no code snippets in
`config.md`. Link to the initialization script and coefficient functions.
Keep the report generic to the current control problem and omit process
history or duplicated source inventories.

Explain the online signal channels precisely. `d_in` is shared by dynamics
and outputs, `dz_in` belongs to custom costs, and `dh_in` belongs to custom
constraints. Empty reference or forecast inputs generally retain stored
values. Explicit zero arrays refresh them to zero. Terminal reference
handling follows the configured shortcut. Tell the caller to retain the
returned `mpc` and provide the input actually applied at the next sample.

Before delivery, statically review the final MATLAB initialization against
the problem equations, including signs, offsets, and units. Check dimensions
and stage-to-column or page mapping against the API. Compare the documented
matrices and affine signals entry by entry with the implementation. Check
optional-channel activation, hard-bound compatibility, and the terminal
reference. Verify the report links and shared function calls so the files
are usable together.

Follow repository execution rules. Unless the user requests runtime
validation, perform static checks and state that MATLAB execution and
closed-loop validation were not performed. When runtime evaluation is
requested, evaluate the specified scenario and requested metrics within
that authorization. Report chosen assumptions and material limitations in
the final delivery.
