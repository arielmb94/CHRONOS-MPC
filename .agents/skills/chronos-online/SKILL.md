---
name: chronos-online
description: Implement or revise the MATLAB online phase of a built CHRONOS MPC controller, including horizon scheduling, solve-time references and updates, nonlinear closed-loop simulation, logging, and plots.
---

# CHRONOS online MPC

Start from the supplied controller initializer, physical problem, coefficient functions, and existing configuration report. Read the [CHRONOS overview](../../../docs/user-guide/chronos-overview.md), [online workflow](../../../docs/user-guide/solving-and-updating-the-mpc.md), and [NMPC methods](../../../docs/advanced-guide/nonlinear-mpc-in-chronos.md). Use the [online API index](../../../docs/api/online/index.md) to check each selected call against the current interface.

Limit implementation to the configured CHRONOS ingredients, the plant simulation, and the requested evaluation. Report potential feasibility, numerical, or performance issues. Solver changes, tuning, route seeds, fallback controls, clipping, and other heuristics require a separate user request.

## Preparation

Create an online script alongside the initializer with MATLAB sections `%% Preparation`, `%% Simulation loop`, and `%% Plotting and results`. Run the initializer once in the script. Reuse its sample period, horizon, state and input ordering, physical parameters, costs, constraints, and coefficient functions.

Build the controller before the first control sample. Never call `build_chronos_mpc` or other CHRONOS initialization functions during online operation, including as recovery. Use only documented, MATLAB Coder-compatible CHRONOS update APIs to modify the built controller online and `mpc_solve` to solve it. Preserve its fixed dimensions and field layout.

Establish the initial measurement, the initial `u_prev` for each controller, simulation duration or stopping rule, reference timing, preview availability, and any required exogenous signals. Ask for missing information that affects the simulation. The prediction horizon and simulation duration serve different purposes. Use delegated choices within their stated scope and record them.

When the objective tracks both a state and its derivative, honor any reference-generation decision the user has already made. Otherwise, explicitly ask whether to retain the supplied derivative target or generate it from state error. Explain the tradeoff in the user's variables: a zero derivative target penalizes movement even while state error calls for it and can provide intentional damping. An error-derived target requests movement toward the target and decays as the error closes.

Keep the supplied reference until the user chooses the error-derived law and specifies a positive time constant for each enabled component (one shared value if explicitly assigned). Compute `(x_ref - x) ./ tau` in derivative units. For frozen LPV use the current target and measurement. For LPV-RTI a varying reference may use the target and aligned predicted state at each tracking stage `i = 1,...,N`. Use only preview available to the controller.

## Select and align the NMPC approximation

Honor an explicitly selected method. Otherwise, start with frozen LPV unless a configured constraint needs a stage-varying state or input schedule or freezing its approximation can block optimization.

- **Frozen LPV is the default.** Hold the measured state and the preceding input values fixed wherever they supply a scheduling point. Use current values for exogenous quantities without preview. Preserve prescribed references and available external forecasts at their configured physical stages, including forecasts that schedule model coefficients. An external forecast can produce varying coefficients even with the state and input schedule frozen.
- **Keep every model helper single-stage.** Call the initializer's dynamics, output, custom-cost (`z`), and custom-constraint (`h`) helpers with fixed-size data for one stage only. For a constant schedule, call the helper once and pass one page or column per result. For a varying schedule, the online caller must loop over stages and fill preallocated coefficient pages, offset columns, and any varying bound columns. Use the same stage data for related quantities. Never pass horizon profiles into a model helper or change it to return them.
- **Use LPV-RTI when a constraint needs predicted-state or predicted-input scheduling and an aligned prediction is available.** Identify which data must vary and explain which limitation the varying schedule addresses. If the required prediction is unavailable, report the limitation and ask for the missing scheduling input. Freeze the resulting sequence of pages during the solve. Both frozen LPV and LPV-RTI use one solve per sample. Follow the NMPC guide for other selected methods.
- **Align RTI by physical time.** On the first sample the builder rollout already starts at the current instant. On subsequent samples use the preceding predictions to align the scheduling data by one sample. Retain the returned `mpc` for the next solve. The first state of the preceding prediction is at the new measurement time, and its second planned input, when available, aligns with the new stage-0 interval. Use the measurement for the first dynamics page. Evaluate dynamics and affine offsets at matching interval starts for stages 0 through `N-1`. Evaluate state-dependent tracking references and state-only constraint coefficients at matching endpoints for stages 1 through `N`. Where the forecast runs out, reuse the last available prediction unless another terminal forecast was specified. Check the API's stage-0 and terminal handling for mixed signals.

- **For LPV-SQP, agree on the iteration cap before implementation.** Use the user's specified positive integer limit. If none was supplied, ask whether to use the default of 5 outer solves per control sample or a different maximum. Count the first `mpc_solve` call toward the cap. Stop early when the maximum absolute stage-by-stage schedule change is at most the tolerance `epsilon`. Use the supplied tolerance or default to `0.01`. Scale changes across parameters with different units before applying the common tolerance. When choosing the tolerance or scales, document them in `config.md` and state the corresponding change in physical units allowed for each scheduling parameter at convergence.

## Implement one sample

1. Take the current plant measurement and assemble the complete `u_prev` in the controller's configured input order and coordinates. For actuator channels, use the commands actually applied in the preceding interval. For virtual channels, retain the values issued by that controller for its preceding interval. Prepare the schedule, references, and known inputs, keeping their column origins explicit.
2. Refresh the configured ingredients whose numerical data change. Reuse the initializer's discretization and matching dynamics updater. For continuous dynamics pass all required continuous coefficients, the sample period, and the mass matrix if configured. Update scheduled output, cost, or constraint signals and varying limits only when needed. Retain the returned `mpc` from every call.
3. Call `[u_k, mpc, iter] = mpc_solve(mpc, x_prev, u_prev, r_in, xN_ref_in, d_in, dz_in, dh_in)`. Map each reference and known input to its configured channel. A single reference column repeats across the horizon. Use `[]` for unused arguments. For stored references and forecasts, `[]` retains the old value, so pass explicit zeros when resetting them. Follow the initializer's terminal-reference setting.
4. Map the first returned action to the configured destinations. Apply only the actuator commands to the plant and hold them constant over the sample interval. Keep virtual commands in the configured controller data flow. Reuse a simulator of the physical nonlinear equations if available. Otherwise implement their right-hand side directly from the problem, sharing physical constants with the predictor. Never generate the plant from LPV matrices or predicted states. Use `ode45` by default for continuous dynamics over absolute sample times and evaluate time-varying physical signals at the integrator time. Carry the integrated endpoint, input history, and returned controller into the next iteration.

For a configured cascade, keep a separate built `mpc` and `u_prev` for each controller. Run each controller at its configured update time. Resolve same-sample dependencies by solving upstream controllers before the downstream controllers that consume their results. When the downstream controller is configured to track a horizon profile, pass the full required upstream sequence. Align its columns to the receiving controller's physical stage times and API argument. Unless the user specifies another rule, use zero-order hold for the handoff. At each receiving time, use the latest available upstream value whose stage time is at or before that time. Keep the final upstream value constant through the rest of the receiving horizon. Advance the plant after computing the actuator commands due at the start of the interval.

## Exceptional solver iterate resets

Retain the returned solver iterate by default, including during routine LPV and LPV-RTI updates. Require both conditions before adding a reset trigger.

1. A distinct event abruptly and materially changes the prediction model, constraints, or objective.
2. A reproducible solver trace or an initial residual analysis tied to relevant tolerances shows that retaining the iterate across the event materially degrades the next solve and warrants reseeding. Check whether the difficulty comes from the starting iterate or from infeasibility of the updated problem.

Use iteration-cap hits and tracking errors to guide diagnosis. When both conditions hold and the current CHRONOS version provides a documented, MATLAB Coder-compatible iterate reset API, request one reset for the first solve after applying the event's updates. Use the current measurement and that controller's complete `u_prev`. Retain the returned iterate for subsequent solves, including further solves at the same sample. If the API is unavailable, report the limitation and use the supported online workflow.

## Evaluate and document

Preallocate logs for the initial state and successive endpoints, applied inputs and their interval start times, actual references, relevant scheduling signals, and solver iterations. Compute each input increment using the preceding value of the same channel, including the first change. Plot the physical signals behind the objectives, their targets, and the configured constraint bounds in consistent units. Show held commands over their actual intervals. If constraints apply throughout continuous motion, evaluate the nonlinear plant between control instants and describe the resolution or event criterion used. Sampled predictions and soft constraints alone cannot certify continuous feasibility.

Check API signatures, dimensions, stage alignment, dynamics signs and units, log lengths, and plot sources statically. Run MATLAB only when the user explicitly requests execution. A chosen simulation duration specifies the script's behavior.

Continue the existing `config.md` in place. Preserve its six headings and add the online findings under the corresponding sections:

- **Scenario and assumptions:** Record newly resolved choices, including duration or stopping rule, available preview, and the derivative-reference decision when applicable. For an enabled law, identify its components and time constants.
- **Online inputs:** Link the online script. Record the selected approximation and its rationale. Describe one sample in call order, including the source and first physical stage of each varying quantity, how the applied command is held, and how the plant advances. If an iterate reset is configured, document the triggering event, what changed, and the evidence that justified the reset.
- **Verification and limitations:** Start from the existing pending metrics and limitations. Record the static checks and execution status. After an authorized run of the current configuration, give each measured metric's value, units, and evaluation interval. Leave unmeasured metrics pending. For a critical constraint, identify the evidence source (optimizer slack, sampled plant state, or intersample plant evaluation) and its resolution where applicable. Close a reported limitation only when the evidence establishes the original requirement.
