%F16_INIT Initialize longitudinal F-16 climb and airspeed MPC.
% Run once before the online loop. Keep the returned mpc between solves.

example_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(example_dir));
addpath(example_dir);
addpath(genpath(fullfile(repo_dir, 'mpc_definition_api')));
addpath(genpath(fullfile(repo_dir, 'solver')));

Ts = 0.02;                 % s, selected 50 Hz update interval
N = 30;                    % selected 0.6 s prediction horizon
p = f16_parameters();
[x_trim, u_trim, trim_residual] = f16_trim(p);
x_prev = x_trim;           % [alpha(rad); V(m/s); q(rad/s); theta(rad)]
u_prev = u_trim;           % [last applied delta_e(rad); thrust(N)]
[Ac, Bc, Bdc, d_model] = f16_mpc_model(x_prev, u_prev, p);

mpc = init_chronos_mpc(N);
mpc = init_mpc_dyn_continuous_forward(mpc, Ac, Bc, Bdc, Ts);

% Track flight-path angle, airspeed, and zero pitch rate. Alpha and theta
% remain free to assume values consistent with the maneuver.
C = [-1, 0, 0, 1;
      0, 1, 0, 0;
      0, 0, 1, 0];
mpc = init_mpc_output(mpc, C, [], []);

% Tunable starting weights; all per-component scales are currently ones
% in the signal's physical unit. Replace with meaningful tracking-error,
% control, and per-sample increment scales when they are available.
s_y = ones(3,1);           % [rad; m/s; rad/s]
w_y = [10000; 1; 100];
Qe = diag(w_y./(s_y.^2));
mpc = init_mpc_Tracking_cost(mpc, Qe);

s_u = ones(2,1);           % [rad; N]
w_u = [5; 4e-10];
Ru = diag(w_u./(s_u.^2));
ru = [0; 2e-5];            % positive linear thrust preference [cost/N]
mpc = init_mpc_Control_cost(mpc, Ru, ru);

s_du = ones(2,1);          % [rad/sample; N/sample]
w_du = [500; 1e-7];
Rdu = diag(w_du./(s_du.^2));
mpc = init_mpc_ControlRate_cost(mpc, Rdu);

% Hard command bounds; no hard per-sample increment limits were selected.
u_min = [-5*pi/36; 0];
u_max = [5*pi/36; 50000];
mpc = init_mpc_control_cnstr(mpc, u_min, u_max);

% Three of four states have specified envelopes. The fourth, theta, gets
% a broad invented finite bound and a low slack penalty for API efficiency.
x_min = [-pi/36; 170; -pi/18; -pi];
x_max = [pi/12; 220; pi/18; pi];
qv_min = [500; 100; 500; 0.1];
qv_max = qv_min;
mpc = init_mpc_state_cnstr(mpc, x_min, x_max, qv_min, qv_max);

% The affine known input is the constant one, including the initial rollout.
mpc = build_chronos_mpc(mpc, x_prev, u_prev, d_model);

% Reference columns start at predicted state stage 1, not at measured x_0.
r_in = zeros(3,N);
for j = 1:N
    maneuver_ref = f16_reference(j*Ts);
    r_in(:,j) = [maneuver_ref; 0];
end
d_in = d_model;            % 1-by-1, repeated at every dynamics stage
