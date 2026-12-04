function [R, V, xB, zB] = calc_hull(VS, H, moth)
% Resistance, displaced volume and centre of buoyancy of the hull,
% interpolated from the table made by make_preCalcHull.
%
% H is the height of the hull bottom above the water (positive UP):
%   H >= 0 hull out of the water, H < 0 immersed.
% H below the deepest table row is clamped to that row (never returns 0).
%
% The table is loaded once and kept in memory (persistent). If you
% regenerate the .mat file under the same name, run "clear calc_hull".
%
% Outputs
% R   [N]   resistance
% V   [m3]  displaced volume
% xB  [m]   x of the centre of buoyancy (boat coordinates)
% zB  [m]   z of the centre of buoyancy (boat coordinates, z down), upright hull

persistent tab file

if isempty(tab) || ~strcmp(file, moth.hull.preCalc)      % first call or new file
    d = load(moth.hull.preCalc);                         % R_ (rows H_, columns VS_), V_, xB_, H_, VS_, meta
    tab.R    = griddedInterpolant({d.H_, d.VS_}, d.R_, 'linear', 'linear');
    tab.V    = griddedInterpolant(d.H_, d.V_, 'linear');
    tab.xB   = griddedInterpolant(d.H_, d.xB_, 'linear');

    % Height of the centre of buoyancy above the keel from the volume column (upright hull):
    % KB(T) = T - (1/V) * integral_0^T V(t) dt,  T = -H = draft
    T  = fliplr(-d.H_);  Vt = fliplr(d.V_);            % draft increasing from 0
    KB = T - cumtrapz(T, Vt) ./ Vt;
    KB(Vt <= 0) = 0;                                    % dry row: V = 0, so zB has no effect there
    tab.zB   = griddedInterpolant(d.H_, moth.hull.z_bottom - fliplr(KB), 'linear');

    tab.Hmin = d.H_(1);
    file = moth.hull.preCalc;
    if isfield(d, 'meta') && abs(d.meta.mass - moth.mass.total) > 0.5
        warning('calc_hull:mass', ['The hull table was made for %.1f kg but the boat is %.1f kg. ' ...
            'Run make_preCalcHull again.'], d.meta.mass, moth.mass.total);
    end
    if isfield(d, 'meta') && ~strcmp(d.meta.brifile, moth.hull.scan)
        warning('calc_hull:scan', ['The hull table was made from %s but moth.hull.scan is %s. ' ...
            'Run make_preCalcHull again.'], d.meta.brifile, moth.hull.scan);
    end
end

if H >= 0                       % hull out of the water
    R = 0; V = 0; xB = 0; zB=0;
    return
end

if H < tab.Hmin                 % deeper than the table: clamp, do not drop to zero
    warning('calc_hull:clamped', ...
        'H = %.3f m is below the table limit %.3f m, clamped.', H, tab.Hmin);
    H = tab.Hmin;
end

R  = max(tab.R(H, VS), 0);      % linear extrapolation in VS, can go negative at low VS
V  = max(tab.V(H), 0);
xB = tab.xB(H);
zB = tab.zB(H);
end
