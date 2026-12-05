# Agent-assisted development

The [CHRONOS overview](chronos-overview.md) introduces the prediction models,
objectives, and constraints you can combine in a controller. CHRONOS provides
two repository skills to help a coding agent implement those ingredients for
your plant and use them online. Use `chronos-config` to set up the controller
and `chronos-online` to implement and simulate the control loop. You can use
either skill on its own to continue an existing controller project.

```{contents}
:local:
:depth: 2
```

## Use the skills in your project

Open your local CHRONOS checkout in a coding agent that can access your
application files. You can ask directly in plain language, for example,
“Use CHRONOS to configure an MPC controller for my plant.” With automatic
skill selection, an agent can load the matching skill when
your request describes the task.

You can also ask for `chronos-config` or `chronos-online` by name. If your
agent needs the skill file directly, look for `SKILL.md` in the corresponding
folder under `.agents/skills/` in the repository.

## Configure the controller

Use `chronos-config` when starting from a control problem or revising an
existing controller definition. The skill translates your plant dynamics and
signals into linear parameter-varying (LPV) models using the methods in
[From nonlinear to LPV models](from-nonlinear-problems-to-lpv-mpc.md). These
models are the starting point for [Nonlinear MPC in CHRONOS](../advanced-guide/nonlinear-mpc-in-chronos.md).
The skill then sets up the MPC ingredients for your problem. It translates
standard MPC constraints into CHRONOS bounds and can formulate custom limits
and objectives for quantities specific to your application. See
[Configuring the MPC controller](configuring-the-mpc-controller.md).

You get a MATLAB initialization script, reusable functions that evaluate the
model and signal coefficients, and a `config.md` report. The report explains
how the controller represents your problem, records assumptions and checks,
and identifies the data the controller will need online.

Give the agent the following information or point it to the files that
already contain it.

| What to provide | What to include |
| --- | --- |
| Plant model | Equations or existing MATLAB functions, parameter values, units, and the range where the model is valid. Include any lookup tables or other data the model uses. |
| States and controls | What the states and commands represent, their order and units, and which states you can measure or estimate. Provide the initial state and previous command, or an equilibrium from which to obtain them. |
| Control task | What to track or regulate, which inputs or input changes to penalize, and any terminal requirement. Include the sample time, prediction horizon, and weights if you have selected them. |
| Custom objectives | Describe any application-specific quantity you want to penalize or reward and how it depends on the states, controls, or known signals. |
| Operating limits | Give the bounds on states, outputs, controls, or control increments. For a custom limit, describe the quantity or geometry to constrain and provide the relevant values and units. |
| Operating conditions | Describe what changes during operation. Identify which references, disturbances, or operating quantities will be available ahead of time. |

If the horizon or weights are still open, the agent will ask you to confirm
values and can suggest a starting point. The script and report record the
agreed values as initial settings for later tuning.

> Use `chronos-config` to configure the controller from the plant equations
> and requirements I provided. Reuse my MATLAB model and ask me for the
> design values you still need. Prepare the initialization script and
> explain the model, assumptions, and online inputs in `config.md`.

## Implement the online loop

Use `chronos-online` once you have a controller definition. For nonlinear
dynamics and signals modeled in LPV form during configuration, the skill
automatically connects your coefficient functions to the online loop. The
generated code reevaluates their coefficients as operating conditions change
and updates the controller before solving. The skill also sets up changes
to configured costs and bounds and passes the current state, previous input,
references, and forecasts to the solver. See
[Solving and updating the MPC](solving-and-updating-the-mpc.md).

The nonlinear MPC (NMPC) strategy determines which operating points to use
across the prediction horizon and when to refresh the models within each
control sample. The skill can implement the update and solve sequence for
any of these three strategies.

- **Frozen LPV** uses the current operating point across the prediction horizon
  and solves once per sample.
- **LPV-RTI** uses the current measurement and predictions from the previous
  sample to build a stage-varying schedule for one solve per sample.
- **LPV-SQP** refines the schedule and solves again within the same sample,
  up to a chosen limit.

If you have a preferred strategy, name it in your request. See
[Nonlinear MPC in CHRONOS](../advanced-guide/nonlinear-mpc-in-chronos.md)
for the differences between these strategies and examples.

Provide the CHRONOS initializer script, coefficient functions, plant model, and existing
`config.md` so the agent can carry the agreed design into simulation.

- Give the starting conditions and simulation duration or stopping rule.
- Provide the reference and disturbance profiles. Specify their timing,
  how values should be obtained between supplied points, and how much
  preview the controller actually has at each sample.
- Specify the results you want to inspect, such as tracking error, peak
  command, or time outside an operating limit.

You get a script that updates and solves the controller at each
sample, advances the plant under the applied commands, and records and
plots the results. The agent updates `config.md` with the online choices,
the checks performed, and any measured results. If you want results from a
MATLAB run, request execution explicitly and say which scenarios to evaluate.

> Use `chronos-online` with my controller initializer and configuration
> report. Implement the closed-loop simulation for the supplied maneuver.
> Run it in MATLAB and report the tracking error, peak command, and any
> excursions outside the specified limits.

## Next step

The next chapter, [From nonlinear to LPV models](from-nonlinear-problems-to-lpv-mpc.md),
explains how to prepare a prediction model. To learn how to set up and run a
CHRONOS MPC controller, continue with the chapters on how to
[configure and build the controller](configuring-the-mpc-controller.md) and
[solve and update it online](solving-and-updating-the-mpc.md).
