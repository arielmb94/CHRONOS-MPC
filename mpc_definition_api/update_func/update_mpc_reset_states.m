function mpc = update_mpc_reset_states(mpc)
% UPDATE_MPC_RESET_STATES Request a one-shot reset at the next solve.
%
%   mpc = UPDATE_MPC_RESET_STATES(mpc) requests a reset on the next
%   MPC_SOLVE call using the stored control sequence in its current order.
%
%   Input:
%     mpc - CHRONOS MPC structure returned by BUILD_CHRONOS_MPC.
%
%   Output:
%     mpc - Updated CHRONOS MPC structure with a pending reset request.

mpc.reset_state = true;

end
