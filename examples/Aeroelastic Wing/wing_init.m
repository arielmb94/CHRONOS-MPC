%WING_INIT Initialize the aeroelastic wing vibration-suppression MPC.
% Run this script once before the online loop. Retain the returned mpc.

example_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(example_dir));
addpath(example_dir);
addpath(genpath(fullfile(repo_dir, 'mpc_definition_api')));
addpath(genpath(fullfile(repo_dir, 'solver')));

Ts = 0.01;                  % s, control update interval
N = 100;                    % 1 s prediction horizon; tunable starting choice
x_prev = [-0.01; pi/18; 0; 0];  % [m; rad; m/s; rad/s] at t = 0
u_prev = 0;                 % rad, flap deflection applied before t = 0
x_ref = zeros(4, 1);       % Full-state tracking reference for online solves

% The first horizon spans t = 0,...,0.99 s, so its prescribed U is 12 m/s.
% Freeze nonlinear stiffness at the measured state for this initial solve.
p = wing_parameters();
U0 = wing_airspeed(0);
[Ac, Bc, Bdc, M] = wing_dynamics(x_prev, U0, p);
[Ch, Dh, Dxuh, Ddh] = wing_motion_envelope();

mpc = init_chronos_mpc(N);
mpc = init_mpc_dyn_continuous_tustin(mpc, Ac, Bc, Bdc, Ts, M);

% Default output is the full state. Unit scales below are placeholders;
% tune physical scales for h, alpha, hdot, and alphadot if available.
w_x = [2e4; 500; 20; 10];
s_x = ones(4, 1);
Qe = diag(w_x ./ (s_x.^2));
mpc = init_mpc_Tracking_cost(mpc, Qe);

w_beta = 2;
s_beta = 1;                % rad; replace with a meaningful effort scale
Ru = w_beta / s_beta^2;
mpc = init_mpc_Control_cost(mpc, Ru);

w_dbeta = 20;
s_dbeta = 1;               % rad per sample; tune the command-change scale
Rdu = w_dbeta / s_dbeta^2;
mpc = init_mpc_ControlRate_cost(mpc, Rdu);

% Hard actuator travel limit; the motion envelope is soft with deliberately
% stronger penalties than CHRONOS's effective default of 50.
mpc = init_mpc_control_cnstr(mpc, -pi/18, pi/18);
h_min = [-0.03; -pi/12];
h_max = [0.03; pi/12];
qv_min = [5000; 500];       % [cost/m; cost/rad] of lower-bound violation
qv_max = qv_min;            % same priority for upper-bound violations
mpc = init_mpc_custom_cnstr(mpc, Ch, Dh, Dxuh, Ddh, ...
                            h_min, h_max, qv_min, qv_max);

% Optional fixed full-state terminal design, after choosing a suitable P:
% mpc = init_mpc_ter_ingredients(mpc, P, true);

% The initial rollout starts from the actual state and previous flap input.
mpc = build_chronos_mpc(mpc, x_prev, u_prev);
