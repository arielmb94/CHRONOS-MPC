function [x_trim, u_trim, residual] = f16_trim(p)
% F16_TRIM Find an admissible low-AoA, 200 m/s, level-flight equilibrium.
%   Offline, base MATLAB only. Scans alpha from -5 to 15 deg in 0.05 deg
%   steps and refines the first admissible sign-changing bracket by bisection.
%   At each alpha, solve CM=0 exactly within a linear stabilator table cell.
%   Then solve Qbar*S*CZ + m*g*cos(alpha)=0 and recover
%   T = -Qbar*S*CX+m*g*sin(alpha). These are the rotated level-flight force
%   balances for q=0 and theta=alpha. No table extrapolation is used.
%   Returns the smallest-alpha admissible root found by this bracket search;
%   a finite scan is not a proof that all mathematical roots were found.
%   Stops before controller construction if no admissible trim is found.

V = 200;
alpha_grid = linspace(-pi/36, pi/12, 401);
[f_left, ~, ~, valid_left] = trim_at_alpha(alpha_grid(1), V, p);
left = alpha_grid(1);
for k = 1:numel(alpha_grid)
    right = alpha_grid(k);
    [f_right, delta_e, T, valid_right] = trim_at_alpha(right, V, p);
    candidate = false;
    alpha = right;
    if valid_right && abs(f_right) < 1e-11
        candidate = true;
    elseif k > 1 && valid_left && valid_right && f_left*f_right < 0
        lo = left; hi = right; flo = f_left;
        for j = 1:60
            alpha = (lo+hi)/2;
            [fm, delta_e, T, valid_mid] = trim_at_alpha(alpha, V, p);
            assert(valid_mid, 'F16:TrimBranchDiscontinuity');
            if abs(fm) < 1e-12, break; end
            if flo*fm <= 0
                hi = alpha;
            else
                lo = alpha; flo = fm;
            end
        end
        candidate = true;
    end
    if candidate && T >= 0 && T <= 50000
        x_trim = [alpha; V; 0; alpha];
        u_trim = [delta_e; T];
        residual = f16_dynamics(x_trim, u_trim, p);
        assert(all(abs(residual) <= [1e-9; 1e-7; 1e-9; 1e-12]), ...
            'F16:TrimResidualTooLarge');
        return
    end
    left = right; f_left = f_right; valid_left = valid_right;
end
error('F16:NoAdmissibleTrim', ...
    'No admissible low-AoA 200 m/s trim found. MPC construction stopped.');
end

function [force_residual, delta_e, T, valid] = trim_at_alpha(alpha, V, p)
force_residual = 0; delta_e = 0; T = 0; valid = false;
P = 0.5*p.rho*V^2*p.S;
for j = 1:4
    lo = p.de_grid_deg(j)*pi/180;
    hi = p.de_grid_deg(j+1)*pi/180;
    c_lo = f16_aerodynamics(alpha, V, 0, lo, p);
    c_hi = f16_aerodynamics(alpha, V, 0, hi, p);
    if c_lo(3)*c_hi(3) <= 0 && c_hi(3) ~= c_lo(3)
        w = -c_lo(3)/(c_hi(3)-c_lo(3));
        delta_e = lo+w*(hi-lo);
        c = f16_aerodynamics(alpha, V, 0, delta_e, p);
        force_residual = (P*c(2)+p.m*p.g*cos(alpha))/(p.m*p.g);
        T = -P*c(1)+p.m*p.g*sin(alpha);
        valid = true;
        return
    end
end
end
