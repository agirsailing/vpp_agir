function [Fbody_N, out] = calc_wings(VairRelBoat_body_mps, moth, env)
%CALC_WINGS  Air drag of everything except the sail: wingbars plus a body term.
%
% Axes: +x forward, +y starboard, +z down.
%
% Input
%   VairRelBoat_body_mps : velocity of the air relative to the boat [3 x N], m/s
%                          (x < 0 when the air comes from ahead, y > 0 when it moves towards starboard)
%   moth, env            : structs from get_boat_params() and get_env_params()
%
% Output
%   Fbody_N : aerodynamic force on the boat [3 x N], N (along the air flow)
%   out     : intermediate results
%
% Model
%   D = 0.5*rho*V^2 * ( CD*S_wings*crossflow + CdA_body )
%   - wingbars run along y, only the flow perpendicular to the bars (x and z components) gives drag
%   - CdA_body is a constant drag area for the sailor, hull and hardware (Beaver Table 3)
%   Source: NASA "Drag Equation" https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/drag-equation/

    S        = moth.wings.S;
    CD       = moth.wings.CD;
    CdA_body = moth.wings.CdA_body;

    if isnan(S) || isnan(CD) || isnan(CdA_body)
        error('Set moth.wings.S, moth.wings.CD and moth.wings.CdA_body in get_boat_params.');
    end

    % Air speed and direction of the flow
    speed_mps = sqrt(sum(VairRelBoat_body_mps.^2, 1));
    flowDirection = zeros(size(VairRelBoat_body_mps));
    moving = speed_mps > 0;
    flowDirection(:, moving) = VairRelBoat_body_mps(:, moving) ./ speed_mps(moving);

    % Dynamic pressure
    q_Pa = 0.5 .* env.air.rho .* speed_mps.^2;

    % Wingbars: only airflow perpendicular to the bars produces cross-flow drag
    crossFlowFactor  = sqrt(flowDirection(1,:).^2 + flowDirection(3,:).^2);
    projectedArea_m2 = S .* crossFlowFactor;

    % Total drag, along the flow
    drag_N  = q_Pa .* (CD .* projectedArea_m2 + CdA_body);
    Fbody_N = flowDirection .* drag_N;

    out.speed_mps = speed_mps;
    out.dynamicPressure_Pa = q_Pa;
    out.drag_N = drag_N;
    out.longitudinalResistance_N = -Fbody_N(1, :);

end
