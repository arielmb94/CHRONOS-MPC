function mpc = build_chronos_mpc(mpc,x_prev,u_prev,d_in,dh_in,x_ref)
% BUILD_CHRONOS_MPC This function must always be called at the end of
% the initialization process. Initializes a feasible stage-local iterate for
% the MPC solver and initializes costs and constraint structures based on
% initialization data. 
%
%   mpc = BUILD_CHRONOS_MPC(mpc, x_prev, u_prev) builds the costs and
%   constraint structures and seeds a stage-local iterate using a system
%   rollout. Call after completing the MPC definition.
%
%   mpc = BUILD_CHRONOS_MPC(mpc, x_prev, u_prev, d_in, dh_in, x_ref) allows the
%   inclusion of reference trajectories and measured disturbances.
%
%   Inputs:
%     mpc    - CHRONOS MPC structure.
%     x_prev - [nx x 1] Current measured state vector.
%     u_prev - [nu x 1] Last applied control input.
%     d_in   - Optional known input for the dynamics and output model. It
%              can be an nd-by-1 column vector or an nd-by-L matrix, where
%              L is the number of supplied horizon stages. A single column
%              is reused across the horizon. If L < N, the last supplied
%              column is reused for the remaining stages; columns beyond
%              the horizon are ignored. Pass [] when this input is not used.
%     dh_in  - Optional known input for the custom-constraint signal. It can
%              be an ndh-by-1 column vector or an ndh-by-L matrix, where L
%              is the number of supplied horizon stages. A single column is
%              reused across the horizon. If L < N, the last supplied
%              column is reused for the remaining stages; columns beyond
%              the horizon are ignored. Pass [] when this input is not used.
%     x_ref  - [nx x 1] (Optional) State reference. Defaults to [].
%
%   Output:
%     mpc    - MPC structure with initialized stage-local primal fields.
%
%   Example - build with no optional runtime signals:
%
%       mpc = build_chronos_mpc(mpc, x_prev, u_prev, [], [], []);

arguments
    mpc
    x_prev
    u_prev
    d_in = []
    dh_in = [] 
    x_ref = []
end

    % allocate stage-local optimization variables and solver workspace
    mpc = build_optimization_variables(mpc);
    
    % init equality constraints
    mpc = genEqualities(mpc);

    % assign constraints rows
    mpc = assign_inequalities(mpc);

    validate_cost_weights(mpc);

    % init soft slacks cost
    mpc = set_soft_cost_qv(mpc);

    % init costs
    mpc = init_costs(mpc);

    mpc.reset_state = false;
    if ~(isnumeric(mpc.t) || islogical(mpc.t)) || ~isscalar(mpc.t) || ...
            ~isreal(mpc.t) || ~isfinite(mpc.t) || mpc.t <= 0
        error('CHRONOS:InvalidBarrierParameter', ...
            'The build-time barrier parameter t must be a finite positive real scalar.');
    end
    mpc.reset_eta_0 = build_reset_eta(mpc.t,mpc.grad_qv_0,size(mpc.v_0),'grad_qv_0');
    mpc.reset_eta_k = build_reset_eta(mpc.t,mpc.grad_qv_k,size(mpc.v_k),'grad_qv_k');
    mpc.reset_eta_ter = build_reset_eta(mpc.t,mpc.grad_qv_ter,size(mpc.v_ter),'grad_qv_ter');

    % preallocate fixed-size Riccati workspace for the online Newton solve
    mpc = preallocate_riccati(mpc);

    % initialize stage-local primal variables
    if ~isempty(d_in)
        mpc.d(:,:) = fill_vec(mpc.d,d_in,1);
    end

    mpc = rollstates(mpc,x_prev,u_prev,x_ref,mpc.d);

    if ~isempty(dh_in)
        mpc.dh(:,:) = fill_vec(mpc.dh,dh_in,1);
    end

    mpc = get_mpc_variables(mpc,mpc.has_du,mpc.tracking_cost,mpc.has_y_cnstr,...
                            mpc.has_h_cnstr,mpc.quad_custom_cost,mpc.lin_custom_cost,...
                            x_prev,u_prev);
    mpc = initialize_inequality_slacks(mpc);
    
end

function eta = build_reset_eta(t,grad_qv,slack_size,weight_name)

if ~isreal(grad_qv) || any(~isfinite(grad_qv(:))) || any(grad_qv(:) <= 0)
    error('CHRONOS:InvalidSlackPenalty', ...
        'Slack weights in %s must be real, finite, and strictly positive.',weight_name);
end

eta = reshape(1 ./ (t .* grad_qv),slack_size);
if any(~isfinite(eta(:))) || any(eta(:) <= 0)
    error('CHRONOS:InvalidSlackPenalty', ...
        'Slack weights in %s must give finite positive reciprocals 1/(t*qv).',weight_name);
end

end

function mpc = initialize_inequality_slacks(mpc)

if isempty(mpc.g_0) && isempty(mpc.g_k) && isempty(mpc.g_ter)
    return
end

% Form raw bound residuals through the production family and row-map path.
mpc.g_0(:) = 0;
mpc.g_k(:,:) = 0;
mpc.g_ter(:) = 0;
mpc.v_0(:) = 0;
mpc.v_k(:,:) = 0;
mpc.v_ter(:) = 0;
mpc = inequality_residuals(mpc,mpc.g_0,mpc.g_k,mpc.g_ter,...
    mpc.has_x_cnstr,mpc.has_u_cnstr,mpc.has_du_cnstr,...
    mpc.has_y_cnstr,mpc.has_h_cnstr);

[mpc.g_0,mpc.v_0] = initialize_inequality_slacks_local(...
    mpc.g_0,mpc.v_0,mpc.ri_0,mpc.v_rows_0,mpc.reset_eta_0,mpc.slack_epsilon);
[mpc.g_k,mpc.v_k] = initialize_inequality_slacks_local(...
    mpc.g_k,mpc.v_k,mpc.ri_k,mpc.v_rows_k,mpc.reset_eta_k,mpc.slack_epsilon);

if ~isempty(mpc.v_ter)
    [mpc.g_ter,mpc.v_ter] = seed_soft_slacks(mpc.ri_ter,mpc.reset_eta_ter);
end

mpc = inequality_residuals(mpc,mpc.g_0,mpc.g_k,mpc.g_ter,...
    mpc.has_x_cnstr,mpc.has_u_cnstr,mpc.has_du_cnstr,...
    mpc.has_y_cnstr,mpc.has_h_cnstr);

end

function [g,v] = initialize_inequality_slacks_local(g,v,ri,v_rows,eta,epsilon)

if isempty(g)
    return
end

g(:,:) = max(-ri,epsilon);
if ~isempty(v)
    [g_soft,v_soft] = seed_soft_slacks(ri(v_rows,:),eta);
    g(v_rows,:) = g_soft;
    v(:,:) = v_soft;
end

end

function [g,v] = seed_soft_slacks(c,eta)

abs_c = abs(c);
scale = max(abs_c,eta);
scaled_c = abs_c ./ scale;
scaled_eta = eta ./ scale;
margin = eta + eta .* (2 .* scaled_eta ./ ...
    (sqrt(scaled_c.^2 + 4 .* scaled_eta.^2) + scaled_c));
g = margin + max(-c,0);
v = margin + max(c,0);

end

function mpc = rollstates(mpc,x_prev,u_prev,x_ref,d)

x_k = x_prev;
u_k_prev = u_prev;
 
for k = 1 : mpc.N
    % Compute Raw Control Input
    if ~isempty(mpc.K) && ~isempty(x_ref)
        % Option 2: Terminal ingredients exist and user pass x_ref
        u_raw = mpc.K * (x_ref - x_k);
    else
        % Option 1: Constant previous input
        u_raw = u_k_prev;
    end

    u_k = u_raw;

% 2. Clip for Rate Constraints (Delta u)
if ~isempty(mpc.has_du_cnstr)
    % Check minimum rate limit
    if ~isempty(mpc.du_cnstr.min_limit)
        du_min_strict = mpc.du_cnstr.min(:,k) + mpc.slack_epsilon;
        u_k = max(u_k_prev + du_min_strict, u_k);
    end
    % Check maximum rate limit
    if ~isempty(mpc.du_cnstr.max_limit)
        du_max_strict = mpc.du_cnstr.max(:,k) - mpc.slack_epsilon;
        u_k = min(u_k_prev + du_max_strict, u_k);
    end
end

% 3. Clip for Absolute Constraints (u)
if ~isempty(mpc.has_u_cnstr)
    % Check minimum absolute limit
    if ~isempty(mpc.u_cnstr.min_limit)
        u_min_strict = mpc.u_cnstr.min(:,k) + mpc.slack_epsilon;
        u_k = max(u_min_strict, u_k);
    end
    % Check maximum absolute limit
    if ~isempty(mpc.u_cnstr.max_limit)
        u_max_strict = mpc.u_cnstr.max(:,k) - mpc.slack_epsilon;
        u_k = min(u_max_strict, u_k);
    end
end

    % 4. Propagate Dynamics
    % x_{k+1} = A*x_k + B*u_k + D*d_k
    x_next = mpc.A(:,:,k) * x_k + mpc.B(:,:,k) * u_k;
    if ~isempty(mpc.dyn_use_d) && any(d(:))
        x_next = x_next + mpc.Bd(:,:,k) * d(:,k);
    end
% clamp x: for safety net in case we are dealing with unstable
% system
if ~isempty(mpc.has_x_cnstr)
    % Check minimum state limits
    if ~isempty(mpc.x_cnstr.min_limit)
        x_min_strict = mpc.x_cnstr.min(:,k) + mpc.slack_epsilon;
            x_next = max(x_min_strict, x_next);
    end

    % Check maximum state limits
    if ~isempty(mpc.x_cnstr.max_limit)
        x_max_strict = mpc.x_cnstr.max(:,k) - mpc.slack_epsilon;
            x_next = min(x_max_strict, x_next);

    end
end

    % 5. Store the stage-local iterate
    mpc.u(:,k) = u_k;
    if ~isempty(mpc.has_du)
        mpc.xu(:,k) = u_k_prev;
    end
    mpc.x(:,k) = x_next;

    % 6. Prepare for next step
    x_k = x_next;
    u_k_prev = u_k;
end

end

function mpc = preallocate_riccati(mpc)
    
    n_interior = mpc.N-1;
    mpc.Q_hat = zeros(mpc.nxe,mpc.nxe,mpc.N);
    mpc.rx_hat = zeros(mpc.nxe,mpc.N);
    mpc.rp_hat = zeros(mpc.nxe,n_interior);
    mpc.rp_hat_0 = zeros(mpc.nxe,1);

    mpc.QA_ric = zeros(mpc.nx,mpc.nx);
    if ~isempty(mpc.has_du)
        mpc.QB_ric = [];
        mpc.G_ric = zeros(mpc.nu,mpc.nx);
    else
        mpc.QB_ric = zeros(mpc.nx,mpc.nu);
        mpc.G_ric = [];
    end
    mpc.LDL_ric = zeros(mpc.nu,mpc.nu,mpc.N);
    mpc.solve_rhs_ric = zeros(mpc.nu,mpc.nxe+1);
    mpc.scaled_rhs_ric = zeros(mpc.nu,mpc.nxe+1,n_interior);
end
