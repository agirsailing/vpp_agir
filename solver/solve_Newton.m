function [X,iter,FLAG,FM] = solve_Newton(X0,env,moth,TWS,TWA)
% SOLVE_NEWTON  Find the state X where all 7 residuals of calc_residuals_Newton are zero.
%
%   [X, iter, FLAG, FM] = solve_Newton(X0, env, moth, TWS, TWA)
%
% Newton solver with a finite-difference Jacobian, step limits and backtracking.
% State X = [VS; heave; heel; pitch; leeway; s; x_crew] (see calc_residuals_Newton).
% Converged when every |residual| is below tolR (1 N, 1 N, 1 Nm, 2 Nm, 1e-3, 1e-3, 1e-3).
% FLAG: 0 ok, 1 max iterations, 2 NaN/Inf or singular Jacobian, 4 no step reduces the residuals
% FM:   force/moment breakdown at the final X (also when FLAG ~= 0)

iter = 0;
FLAG = 0;
dX   = [1e-3; 1e-3; 1e-4; 1e-4; 1e-4; 1e-3; 1e-3];                 % finite-difference steps
tolR = [1; 1; 1; 2; 1e-3; 1e-3; 1e-3];                              % convergence tolerances
max_step = [0.3; 0.02; deg2rad(1); deg2rad(0.5); deg2rad(0.5); 0.2; 0.1];

X = X0;
[R,~] = calc_residuals_Newton(X, env, moth, TWS, TWA);
if any(~isfinite(R)), FLAG = 2; end

while FLAG == 0
    if all(abs(R) < tolR), break; end          % converged
    iter = iter + 1;
    if iter > 150, FLAG = 1; break; end

    % Finite-difference Jacobian
    J = zeros(7,7);
    for k = 1:7
        X_pert = X;
        X_pert(k) = X_pert(k) + dX(k);
        [R_pert,~] = calc_residuals_Newton(X_pert, env, moth, TWS, TWA);
        J(:,k) = (R_pert - R) / dX(k);
    end
    if any(~isfinite(J(:))), FLAG = 2; break; end

    % Newton step, scaled as a whole so that no component exceeds its limit
    warning('off', 'MATLAB:singularMatrix');
    step = J \ R;
    warning('on', 'MATLAB:singularMatrix');
    if any(~isfinite(step))                    % singular matrix
        FLAG = 2;
        break;
    end

    scale = min(1, min(max_step ./ max(abs(step), eps)));
    step  = scale*step;

    % Backtracking: halve the step until the scaled residual norm decreases
    f0 = norm(R ./ tolR);
    t = 1; accepted = false;
    for m = 1:8
        Xn = X - t*step;
        % Keep the state inside physical limits during the line search
        Xn(1) = max(Xn(1), 0.5);
        Xn(2) = min(max(Xn(2), 0.05), moth.main_strut.span + 0.155);   % foil stays in the water, hull at most 0.155 m deep (hull table limit).
        Xn(3) = min(max(Xn(3), deg2rad(-40)), deg2rad(40));
        Xn(4) = min(max(Xn(4), deg2rad(-15)), deg2rad(15));
        Xn(6) = min(max(Xn(6), moth.control.s_min), moth.control.s_max);
        Xn(7) = min(max(Xn(7), moth.wings.x_aft), moth.wings.x_aft + moth.wings.length);
        [Rn,~] = calc_residuals_Newton(Xn, env, moth, TWS, TWA);
        if all(isfinite(Rn)) && norm(Rn ./ tolR) < f0
            accepted = true; break;
        end
        t = t/2;
    end
    if ~accepted, FLAG = 4; break; end

    X = Xn; R = Rn;
end

[~,FM] = calc_residuals_Newton(X, env, moth, TWS, TWA);
end
