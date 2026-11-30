% Initialize the point-unicycle MPC for the obstacle-avoidance example.
example_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(example_dir));
addpath(example_dir, genpath(fullfile(repo_dir,'mpc_definition_api')), ...
    genpath(fullfile(repo_dir,'solver')));

theta0 = 0;            % rad
u_prev = [0.5; 0];     % m/s, rad/s
Ts = 0.1;              % s, tunable sampling interval
x_prev = [-10; -10; theta0];
r_in = [10; 10];
N = 30;

[Ac,Bc,Bdc,d_in] = unicycle_dynamics(x_prev,u_prev);
Ch = unicycle_obstacle(x_prev);
mpc = init_chronos_mpc(N);
mpc = init_mpc_dyn_continuous_forward(mpc,Ac,Bc,Bdc,Ts);
mpc = init_mpc_output(mpc,[1 0 0; 0 1 0],[],[]);

% Tune scales to characteristic position errors and actuator commands.
position_scale = ones(2,1);
control_scale = ones(2,1);
mpc = init_mpc_Tracking_cost(mpc,diag(1 ./ position_scale.^2));
mpc = init_mpc_Control_cost(mpc,diag(0.1 ./ control_scale.^2));
obstacle_slack_cost = 1e6; % Cost per metre of lower-bound violation
mpc = init_mpc_custom_cnstr(mpc,Ch,[],[],[],2,[], ...
    obstacle_slack_cost,[]);
mpc = build_chronos_mpc(mpc,x_prev,u_prev,d_in);
