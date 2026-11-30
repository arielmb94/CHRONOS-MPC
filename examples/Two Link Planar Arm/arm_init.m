%ARM_INIT Initialize the two-link planar arm MPC controller.
% Run once before the online loop and retain the returned mpc.

example_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(example_dir));
addpath(example_dir);
addpath(genpath(fullfile(repo_dir, 'mpc_definition_api')));
addpath(genpath(fullfile(repo_dir, 'solver')));

Ts = 0.05;                 % s, selected control update interval
N = 40;                    % selected 2 s prediction horizon
x_prev = zeros(4,1);      % [q1; q2; dq1; dq2] at the first sample
u_prev = zeros(2,1);      % motor torques actually applied before it
r_in = zeros(4,1);        % first full-state target; update online as needed

p = arm_parameters();
[Ac, Bc, Bdc, M] = arm_dynamics(x_prev, p);
[Ch, Dh, Dxuh, Ddh] = arm_joint_signal();

mpc = init_chronos_mpc(N);
mpc = init_mpc_dyn_continuous_tustin(mpc, Ac, Bc, Bdc, Ts, M);

% The default tracking output is y = x in the specified state order.
% Unit scales are placeholders; tune physical angular-error and
% velocity-error scales if meaningful values become available.
s_x = ones(4,1);
w_x = [20; 20; 2; 2];
Qe = diag(w_x./(s_x.^2));
mpc = init_mpc_Tracking_cost(mpc, Qe);

% Penalize changes in both torques per sample, from the last applied u.
s_du = ones(2,1);          % torque-unit increment per sample
w_du = [1; 1];
Rdu = diag(w_du./(s_du.^2));
mpc = init_mpc_ControlRate_cost(mpc, Rdu);

% Joint position bounds are soft in CHRONOS. The default slack penalty
% applies; increase either side's penalty to discourage violations.
h_min = [-pi; -2*pi];
h_max = [pi; 2*pi];
qv = []; % Default soft penalty. Pass a higher qv_min or qv_max to discourage violations.
mpc = init_mpc_custom_cnstr(mpc, Ch, Dh, Dxuh, Ddh, ...
                            h_min, h_max, qv, qv);

% Optional full-state terminal design, after selecting a suitable P:
% mpc = init_mpc_ter_ingredients(mpc, P, true);

mpc = build_chronos_mpc(mpc, x_prev, u_prev);
