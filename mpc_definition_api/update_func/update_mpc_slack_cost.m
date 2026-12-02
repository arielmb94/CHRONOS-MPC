function mpc = update_mpc_slack_cost(mpc, cnstr, qv_min, qv_max)
% UPDATE_MPC_SLACK_COST Update soft-constraint violation penalties.
%
%   mpc = UPDATE_MPC_SLACK_COST(mpc, cnstr, qv_min, qv_max) replaces the
%   lower- and/or upper-bound violation penalties for an initialized soft
%   constraint. Pass one of these structures as cnstr:
%
%       mpc.x_cnstr    predicted-state constraints
%       mpc.y_cnstr    output constraints
%       mpc.h_cnstr    custom-signal constraints
%
%   Use [] to leave either penalty unchanged. The corresponding lower or
%   upper bound must already exist. Larger qv values make violations more
%   costly, while the constraint remains soft and may still be violated
%   when it cannot be satisfied.
%
%   A penalty may be a scalar, an n-by-1 vector, or a time-varying n-by-L
%   matrix, where n is nx, ny, or nh for the selected constraint and L is
%   the number of supplied horizon stages. If L < N, the last supplied
%   column is reused for the remaining stages. Supply finite, strictly
%   positive penalties.
%
%   Inputs:
%     mpc     - Built CHRONOS MPC structure.
%     cnstr   - Initialized mpc.x_cnstr, mpc.y_cnstr, or mpc.h_cnstr.
%     qv_min  - Optional lower-bound penalty: scalar, n-by-1, or n-by-L.
%     qv_max  - Optional upper-bound penalty: scalar, n-by-1, or n-by-L.
%
%   Output:
%     mpc     - Updated CHRONOS MPC structure.
%
%   Example - update only state lower-bound penalties:
%
%       mpc = update_mpc_slack_cost(mpc, mpc.x_cnstr, qv_min, []);

if isempty(cnstr)
    return
end
cache_0 = ~isempty(cnstr.use_k0) && ~isempty(mpc.reset_eta_0);
cache_k = ~isempty(mpc.reset_eta_k);
cache_ter = ~isempty(cnstr.use_ter) && ~isempty(mpc.reset_eta_ter);

if ~isempty(qv_min) && ~isempty(cnstr.min_limit)
    if isscalar(qv_min)
        if ~isempty(cnstr.use_k0)
            mpc.grad_qv_0(cnstr.min_row_v_0) = qv_min;
        end

        if ~isempty(mpc.grad_qv_k)
            mpc.grad_qv_k(cnstr.min_row_v_k,:) = qv_min;
        end

        if ~isempty(cnstr.use_ter)
            mpc.grad_qv_ter(cnstr.min_ineqRow_ter) = qv_min;
        end

        if cache_0 || cache_k || cache_ter
            if cache_0
                penalty = mpc.grad_qv_0(cnstr.min_row_v_0(1));
            elseif cache_k
                penalty = mpc.grad_qv_k(cnstr.min_row_v_k(1),1);
            else
                penalty = mpc.grad_qv_ter(cnstr.min_ineqRow_ter(1));
            end
            eta_min = 1 ./ (mpc.t .* penalty);
            if cache_0
                mpc.reset_eta_0(cnstr.min_row_v_0) = eta_min;
            end
            if cache_k
                mpc.reset_eta_k(cnstr.min_row_v_k,:) = eta_min;
            end
            if cache_ter
                mpc.reset_eta_ter(cnstr.min_ineqRow_ter) = eta_min;
            end
        end
    else
        if ~isempty(cnstr.use_k0)
            mpc.grad_qv_0(cnstr.min_row_v_0) = qv_min(cnstr.rows_k0,1);
            if cache_0
                mpc.reset_eta_0(cnstr.min_row_v_0) = ...
                    1 ./ (mpc.t .* mpc.grad_qv_0(cnstr.min_row_v_0));
            end
        end

        if ~isempty(mpc.grad_qv_k)
            mpc.grad_qv_k(cnstr.min_row_v_k,:) = ...
                fill_vec(mpc.grad_qv_k(cnstr.min_row_v_k,:),qv_min,1);
            if cache_k
                for k = 1:size(mpc.grad_qv_k,2)
                    for i = 1:numel(cnstr.min_row_v_k)
                        row = cnstr.min_row_v_k(i);
                        mpc.reset_eta_k(row,k) = 1 ./ (mpc.t .* mpc.grad_qv_k(row,k));
                    end
                end
            end
        end

        if ~isempty(cnstr.use_ter)
            ter_col = min(size(qv_min,2),mpc.N);
            mpc.grad_qv_ter(cnstr.min_ineqRow_ter) = qv_min(cnstr.rows_ter,ter_col);
            if cache_ter
                mpc.reset_eta_ter(cnstr.min_ineqRow_ter) = ...
                    1 ./ (mpc.t .* mpc.grad_qv_ter(cnstr.min_ineqRow_ter));
            end
        end
    end
end

if ~isempty(qv_max) && ~isempty(cnstr.max_limit)
    if isscalar(qv_max)
        if ~isempty(cnstr.use_k0)
            mpc.grad_qv_0(cnstr.max_row_v_0) = qv_max;
        end

        if ~isempty(mpc.grad_qv_k)
            mpc.grad_qv_k(cnstr.max_row_v_k,:) = qv_max;
        end

        if ~isempty(cnstr.use_ter)
            mpc.grad_qv_ter(cnstr.max_ineqRow_ter) = qv_max;
        end

        if cache_0 || cache_k || cache_ter
            if cache_0
                penalty = mpc.grad_qv_0(cnstr.max_row_v_0(1));
            elseif cache_k
                penalty = mpc.grad_qv_k(cnstr.max_row_v_k(1),1);
            else
                penalty = mpc.grad_qv_ter(cnstr.max_ineqRow_ter(1));
            end
            eta_max = 1 ./ (mpc.t .* penalty);
            if cache_0
                mpc.reset_eta_0(cnstr.max_row_v_0) = eta_max;
            end
            if cache_k
                mpc.reset_eta_k(cnstr.max_row_v_k,:) = eta_max;
            end
            if cache_ter
                mpc.reset_eta_ter(cnstr.max_ineqRow_ter) = eta_max;
            end
        end
    else
        if ~isempty(cnstr.use_k0)
            mpc.grad_qv_0(cnstr.max_row_v_0) = qv_max(cnstr.rows_k0,1);
            if cache_0
                mpc.reset_eta_0(cnstr.max_row_v_0) = ...
                    1 ./ (mpc.t .* mpc.grad_qv_0(cnstr.max_row_v_0));
            end
        end

        if ~isempty(mpc.grad_qv_k)
            mpc.grad_qv_k(cnstr.max_row_v_k,:) = ...
                fill_vec(mpc.grad_qv_k(cnstr.max_row_v_k,:),qv_max,1);
            if cache_k
                for k = 1:size(mpc.grad_qv_k,2)
                    for i = 1:numel(cnstr.max_row_v_k)
                        row = cnstr.max_row_v_k(i);
                        mpc.reset_eta_k(row,k) = 1 ./ (mpc.t .* mpc.grad_qv_k(row,k));
                    end
                end
            end
        end

        if ~isempty(cnstr.use_ter)
            ter_col = min(size(qv_max,2),mpc.N);
            mpc.grad_qv_ter(cnstr.max_ineqRow_ter) = qv_max(cnstr.rows_ter,ter_col);
            if cache_ter
                mpc.reset_eta_ter(cnstr.max_ineqRow_ter) = ...
                    1 ./ (mpc.t .* mpc.grad_qv_ter(cnstr.max_ineqRow_ter));
            end
        end
    end
end
end
