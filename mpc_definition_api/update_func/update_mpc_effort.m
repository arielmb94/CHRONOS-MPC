function mpc = update_mpc_effort(mpc,t)
% UPDATE_MPC_EFFORT Set the barrier parameter for a built controller.
%
%   mpc = UPDATE_MPC_EFFORT(mpc, t) changes a built controller's barrier
%   parameter for subsequent solves.
%
%   Inputs:
%     mpc - CHRONOS MPC structure returned by BUILD_CHRONOS_MPC.
%     t   - Finite positive real scalar with the same numeric type as mpc.t.
%
%   Output:
%     mpc - Updated CHRONOS MPC structure.

mpc.t = t;
for i = 1:numel(mpc.reset_eta_0)
    mpc.reset_eta_0(i) = 1 ./ (mpc.t .* mpc.grad_qv_0(i));
end
for i = 1:numel(mpc.reset_eta_k)
    mpc.reset_eta_k(i) = 1 ./ (mpc.t .* mpc.grad_qv_k(i));
end
for i = 1:numel(mpc.reset_eta_ter)
    mpc.reset_eta_ter(i) = 1 ./ (mpc.t .* mpc.grad_qv_ter(i));
end

end
