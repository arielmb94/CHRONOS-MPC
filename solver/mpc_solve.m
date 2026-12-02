function [u0,mpc,iter] = mpc_solve(mpc,x_prev,u_prev,r_in,xN_ref_in,...
                                   d_in,dz_in,dh_in)
% MPC_SOLVE Solve the current MPC problem.
%
%   [u0, mpc, iter] = MPC_SOLVE(mpc, x_prev, u_prev, r_in, xN_ref_in, ...
%       d_in, dz_in, dh_in) solves the current MPC problem.
%
%   Inputs:
%     mpc       - CHRONOS MPC structure with the persistent stage-local
%                 iterate.
%     x_prev    - nx column vector, last measured or estimated system state
%                 value.
%     u_prev    - nu column vector, control action applied to the system on
%                 the previous sampling time.
%     r_in      - Optional tracking reference. It can be an ny-by-1 column
%                 vector or an ny-by-L matrix, where L is the number of
%                 supplied horizon stages. A single column is reused for all
%                 stages. If L < N, the last supplied column is reused for
%                 the remaining stages; columns beyond the horizon are
%                 ignored. Pass [] when tracking is not used.
%     xN_ref_in - Optional nx column vector, reference for the terminal state
%                 xN of the prediction horizon. Required with terminal
%                 ingredients unless xN_ref_is_y was enabled during terminal
%                 initialization. With that shortcut, [] copies the current
%                 stored terminal tracking reference mpc.r_ter; the tracking
%                 output must be the full state in the same component order.
%                 A nonempty xN_ref_in overrides the shortcut. Pass [] when
%                 terminal ingredients are not used.
%     d_in      - Optional known input for the dynamics and output model. It
%                 can be an nd-by-1 column vector or an nd-by-L matrix. A
%                 single column is reused for all stages. If L < N, the last
%                 supplied column is reused for the remaining stages; columns
%                 beyond the horizon are ignored. Pass [] when this input is
%                 not used.
%     dz_in     - Optional known input for the custom-cost signal z. It can
%                 be an ndz-by-1 column vector or an ndz-by-L matrix. A
%                 single column is reused for all stages. If L < N, the last
%                 supplied column is reused for the remaining stages; columns
%                 beyond the horizon are ignored. Pass [] when this input is
%                 not used.
%     dh_in     - Optional known input for the custom-constraint signal h. It
%                 can be an ndh-by-1 column vector or an ndh-by-L matrix. A
%                 single column is reused for all stages. If L < N, the last
%                 supplied column is reused for the remaining stages; columns
%                 beyond the horizon are ignored. Pass [] when this input is
%                 not used.
%
%   Output:
%     u0   - nu column vector, first step of the control action sequence
%            computed as the solution to the MPC problem.
%     mpc  - Updated CHRONOS MPC structure. Retain it and pass it to the
%            next call to MPC_SOLVE.
%     iter - Number of iterations required for the MPC optimization problem.
%
%   Example - solve with no optional runtime signals:
%
%       [u0, mpc, iter] = mpc_solve(mpc, x_prev, u_prev, [], [], [], [], []);


% handle input vector sizes
len_r_in = size(r_in,2);
if ~isempty(r_in)
    mpc.r(:,:) = fill_vec(mpc.r,r_in,1);
    if ~isempty(mpc.y_use_k0), mpc.r_0(:) = r_in(mpc.y_rows_k0,1); end
    if ~isempty(mpc.y_use_ter)
        ter_col = len_r_in;
        if ter_col > mpc.N, ter_col = mpc.N; end
        mpc.r_ter(:) = r_in(mpc.y_rows_ter,ter_col);
    end
end

if ~isempty(d_in)
    mpc.d(:,:) = fill_vec(mpc.d,d_in,1);
end

if ~isempty(dz_in)
    mpc.dz(:,:) = fill_vec(mpc.dz,dz_in,1);
end

if ~isempty(dh_in)
    mpc.dh(:,:) = fill_vec(mpc.dh,dh_in,1);
end

if ~isempty(mpc.ter_ingredients)
    if ~isempty(mpc.xN_ref_is_y) && isempty(xN_ref_in)
        mpc.xN_ref(:) = mpc.r_ter;
    else
        mpc.xN_ref(:) = xN_ref_in;
    end
end

% Recompute gradient/hessian if cost terms have been updated
if ~isempty(mpc.tracking_cost)
    if mpc.update_tracking
        mpc = update_tracking_cost(mpc,mpc.update_tracking);
    end
end
if ~isempty(mpc.quad_custom_cost)
    if mpc.update_customcost_quad
        mpc = update_custom_cost_quad(mpc,mpc.update_customcost_quad);
    end
end
if ~isempty(mpc.lin_custom_cost)
    if mpc.update_customcost_lin
        mpc = update_custom_cost_lin(mpc,mpc.update_customcost_lin);
    end
end
if mpc.recompute_cost_hess
    mpc = update_mpc_f0_hess(mpc,mpc.tracking_cost,...
        mpc.quad_control_cost,mpc.controlrate_cost,mpc.quad_custom_cost,...
        mpc.ter_ingredients);
end

% update dynamics equality RHS
mpc = update_mpc_beq(mpc,x_prev,mpc.A(:,:,1),mpc.dyn_use_d);

reset_requested = isfield(mpc,'reset_state') && mpc.reset_state;
if reset_requested
    mpc.x = reset_state_rollout(mpc.x,x_prev,mpc.u,mpc.A,mpc.B,...
        mpc.Bd,mpc.d,mpc.dyn_use_d,mpc.N);
    if ~isempty(mpc.has_du)
        mpc.xu(:,:) = mpc.u;
    end
end

% Set Newton solver condition at start
continue_Newton = true;
iter = 0;

mpc = get_mpc_variables(mpc,mpc.has_du,mpc.tracking_cost,mpc.has_y_cnstr,...
                         mpc.has_h_cnstr,mpc.quad_custom_cost,mpc.lin_custom_cost,...
                         x_prev,u_prev);

if reset_requested
    if ~isempty(mpc.g_0) || ~isempty(mpc.g_k) || ~isempty(mpc.g_ter)
        if ~isempty(mpc.ri_0)
            mpc.ri_0(:) = 0;
        end
        if ~isempty(mpc.ri_k)
            mpc.ri_k(:,:) = 0;
        end
        if ~isempty(mpc.ri_ter)
            mpc.ri_ter(:) = 0;
        end

        if ~isempty(mpc.has_x_cnstr)
            mpc = inequality_state_wrapper(mpc,mpc.x_cnstr);
        end
        if ~isempty(mpc.has_u_cnstr)
            mpc = inequality_control_wrapper(mpc,mpc.u_cnstr);
        end
        if ~isempty(mpc.has_du_cnstr)
            mpc = inequality_control_rate_wrapper(mpc,mpc.du_cnstr);
        end
        if ~isempty(mpc.has_y_cnstr)
            mpc = inequality_output_wrapper(mpc,mpc.y_cnstr);
        end
        if ~isempty(mpc.has_h_cnstr)
            mpc = inequality_custom_wrapper(mpc,mpc.h_cnstr);
        end

        if ~isempty(mpc.g_0)
            [mpc.g_0,mpc.v_0] = reset_stage_slacks(mpc.g_0,mpc.v_0,...
                mpc.ri_0,mpc.v_rows_0,mpc.reset_eta_0,mpc.slack_epsilon);
        end
        if ~isempty(mpc.g_k)
            [mpc.g_k,mpc.v_k] = reset_stage_slacks(mpc.g_k,mpc.v_k,...
                mpc.ri_k,mpc.v_rows_k,mpc.reset_eta_k,mpc.slack_epsilon);
        end
        if ~isempty(mpc.g_ter)
            [mpc.g_ter,mpc.v_ter] = reset_terminal_slacks(...
                mpc.g_ter,mpc.v_ter,mpc.ri_ter,mpc.reset_eta_ter);
        end
    end
    mpc.reset_state = false;
end

lambda2 = 1;

while (lambda2 < 0 || mpc.eps <= lambda2*0.5) && ...
        continue_Newton && iter < mpc.max_iter

    mpc = grad_f0_MPC(mpc,mpc.quad_control_cost,mpc.lin_control_cost,...
        mpc.controlrate_cost,mpc.tracking_cost,mpc.quad_custom_cost,...
        mpc.lin_custom_cost,mpc.ter_ingredients);

    mpc = equality_residuals(mpc,mpc.has_du);

    if ~isempty(mpc.g_0) || ~isempty(mpc.g_k) || ~isempty(mpc.g_ter)
        mpc = inequality_residuals(mpc,mpc.g_0,mpc.g_k,mpc.g_ter,...
            mpc.has_x_cnstr,mpc.has_u_cnstr,mpc.has_du_cnstr,...
            mpc.has_y_cnstr,mpc.has_h_cnstr);
    end

    mpc = reduced_KKT_elements(mpc,mpc.has_u_cnstr,mpc.has_du_cnstr,...
        mpc.has_x_cnstr,mpc.has_y_cnstr,mpc.has_h_cnstr,...
        mpc.g_0,mpc.g_k,mpc.g_ter);

    if ~isempty(mpc.has_du)
        mpc = riccati_KKT_du(mpc);
    else
        mpc = riccati_KKT(mpc);
    end

    if ~isempty(mpc.g_0) || ~isempty(mpc.g_k) || ~isempty(mpc.g_ter)
        mpc = recover_slacks(mpc,mpc.has_x_cnstr,mpc.has_u_cnstr,...
            mpc.has_du_cnstr,mpc.has_y_cnstr,mpc.has_h_cnstr);
    end

    lambda2 = get_lambda2(mpc);

    % Feasibility line search
    [mpc.g_0,mpc.g_k,mpc.g_ter,mpc.v_0,mpc.v_k,mpc.v_ter,mpc.u,mpc.x,...
        mpc.xu,continue_Newton] = line_search_local(mpc.g_0,mpc.g_k,...
        mpc.g_ter,mpc.v_0,mpc.v_k,mpc.v_ter,mpc.u,mpc.x,mpc.xu,...
        mpc.delta_g_0,mpc.delta_g_k,mpc.delta_g_ter,...
        mpc.delta_v_0,mpc.delta_v_k,mpc.delta_v_ter,mpc.delta_u,...
        mpc.delta_xe,mpc.x_col,mpc.xu_col,mpc.has_du,mpc.Beta,mpc.min_l,...
        continue_Newton);
    mpc = get_mpc_variables(mpc,mpc.has_du,mpc.tracking_cost,mpc.has_y_cnstr,...
                             mpc.has_h_cnstr,mpc.quad_custom_cost,mpc.lin_custom_cost,...
                             x_prev,u_prev);
    iter = iter+1;
end

mpc.lambda2 = lambda2;
u0 = mpc.u(:,1);

end

function x = reset_state_rollout(x,x_prev,u,A,B,Bd,d,dyn_use_d,N)
x_k = x_prev;
for k = 1:N
    x_k = A(:,:,k)*x_k + B(:,:,k)*u(:,k);
    if ~isempty(dyn_use_d)
        x_k = x_k + Bd(:,:,k)*d(:,k);
    end
    x(:,k) = x_k;
end
end

function [g,v] = reset_stage_slacks(g,v,ri,v_rows,eta,epsilon)
for k = 1:size(g,2)
    next_row = 1;
    for soft_index = 1:numel(v_rows)
        soft_row = v_rows(soft_index);
        for row = next_row:soft_row-1
            g(row,k) = max(-ri(row,k),epsilon);
        end

        [g_soft,v_soft] = reset_soft_slack(ri(soft_row,k),eta(soft_index,k));
        g(soft_row,k) = g_soft;
        v(soft_index,k) = v_soft;
        next_row = soft_row+1;
    end

    for row = next_row:size(g,1)
        g(row,k) = max(-ri(row,k),epsilon);
    end
end
end

function [g,v] = reset_terminal_slacks(g,v,ri,eta)
for row = 1:numel(g)
    [g_soft,v_soft] = reset_soft_slack(ri(row),eta(row));
    g(row) = g_soft;
    v(row) = v_soft;
end
end

function [g,v] = reset_soft_slack(c,eta)
margin = eta + eta*(eta/(abs(c)+eta));
g = margin + max(-c,0);
v = margin + max(c,0);
end

function [g_0,g_k,g_ter,v_0,v_k,v_ter,u,x,xu,continue_Newton] = ...
    line_search_local(g_0,g_k,g_ter,v_0,v_k,v_ter,u,x,xu,...
    delta_g_0,delta_g_k,delta_g_ter,delta_v_0,delta_v_k,delta_v_ter,...
    delta_u,delta_xe,x_col,xu_col,has_du,Beta,min_l,continue_Newton)
l = 1;
g_0_hat = g_0+l*delta_g_0;
g_k_hat = g_k+l*delta_g_k;
g_ter_hat = g_ter+l*delta_g_ter;
v_0_hat = v_0+l*delta_v_0;
v_k_hat = v_k+l*delta_v_k;
v_ter_hat = v_ter+l*delta_v_ter;

feas = all(g_0_hat(:)>0) && all(g_k_hat(:)>0) && all(g_ter_hat(:)>0) && ...
       all(v_0_hat(:)>0) && all(v_k_hat(:)>0) && all(v_ter_hat(:)>0);

if ~feas
    while ~feas
        l = l*Beta;

        g_0_hat = g_0+l*delta_g_0;
        g_k_hat = g_k+l*delta_g_k;
        g_ter_hat = g_ter+l*delta_g_ter;
        v_0_hat = v_0+l*delta_v_0;
        v_k_hat = v_k+l*delta_v_k;
        v_ter_hat = v_ter+l*delta_v_ter;

        feas = all(g_0_hat(:)>0) && all(g_k_hat(:)>0) && all(g_ter_hat(:)>0) && ...
               all(v_0_hat(:)>0) && all(v_k_hat(:)>0) && all(v_ter_hat(:)>0);
    end
    if l<min_l
        continue_Newton = false;
    end
end

g_0(:) = g_0_hat;
g_k(:,:) = g_k_hat;
g_ter(:) = g_ter_hat;
v_0(:) = v_0_hat;
v_k(:,:) = v_k_hat;
v_ter(:) = v_ter_hat;
u(:,:) = u+l*delta_u;
x(:,:) = x+l*delta_xe(x_col,:);
if ~isempty(has_du)
    xu(:,:) = xu+l*delta_xe(xu_col,:);
end
end
