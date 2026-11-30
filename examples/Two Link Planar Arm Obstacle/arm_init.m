% Two-link obstacle benchmark. Run this script to build the controller.
example_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(example_dir));
addpath(example_dir,genpath(fullfile(repo_dir,'mpc_definition_api')), ...
    genpath(fullfile(repo_dir,'solver')));

Ts = 0.01;
N = 60;
x_prev = [-pi/2;-pi/2;0;0];
r_in = [pi/2;pi/2;0;0];
[Ac,Bc,Bdc,M,d_in] = arm_dynamics(x_prev);
u_prev = -Bc(3:4,:)\d_in;
[Ch,h_max] = arm_bounds(x_prev);

mpc = init_chronos_mpc(N);
mpc = init_mpc_dyn_continuous_forward(mpc,Ac,Bc,Bdc,Ts,M);
% Tune scales to representative joint errors and per-sample torque changes.
state_scale = ones(4,1);
increment_scale = ones(2,1);
mpc = init_mpc_Tracking_cost(mpc,diag([10;10;1;1]./state_scale.^2));
mpc = init_mpc_ControlRate_cost(mpc,diag([0.1;0.1]./increment_scale.^2));
% Choose P before enabling this call. true reuses the tracking reference.
% mpc = init_mpc_ter_ingredients(mpc, P, true);
qv_max = [100*ones(4,1);1e5*ones(4,1)];
mpc = init_mpc_custom_cnstr(mpc,Ch,[],[],[],[],h_max,[],qv_max);
mpc = build_chronos_mpc(mpc,x_prev,u_prev,d_in);
