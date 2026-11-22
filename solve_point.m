function p = solve_point(env, moth, TWS, TWA, Xh0)
% SOLVE_POINT  Solve one (TWS, TWA) point twice, once from a hull-borne start and once from
% a foiling start, and keep the FASTEST VALID solution.
%
%   TWS [m/s], TWA [rad]
%   Xh0   start guess [VS; heave; heel; pitch; leeway; s; x_crew] for the hull-borne attempt
%         (use p.Xh of the previous TWA). The foiling attempt always starts from a fixed guess:
%         heel at its target, s = 1.5, which converges much better than a large starting heel.
%
% Output struct p
%   p.ok      true if at least one valid solution was found
%   p.mode    'hull', 'foil' or 'none'
%   p.X       the chosen solution (NaN if none)
%   p.FM      force and moment breakdown of the chosen solution
%   p.Xh, p.Xf, p.flagh, p.flagf   both attempts

% The heel target fades from full (upwind) to zero (dead downwind)
fade = (cos(TWA) + 1)/2;
mh = moth;  mh.heel_target = moth.heel_target_disp    * fade;   % hull-borne settings
mf = moth;  mf.heel_target = moth.heel_target_foiling * fade;   % foiling settings

[Xh, ~, flagh, FMh] = solve_Newton(Xh0, env, mh, TWS, TWA);
Xf0 = [min(max(1.7*TWS,6),12); moth.depth_foil_flying; mf.heel_target; 0; deg2rad(-1); 1.5; 1.5];
[Xf, ~, flagf, FMf] = solve_Newton(Xf0, env, mf, TWS, TWA);

% A hull-borne solution must really have the hull in the water, a foiling one must have it clear
clear_h = moth.mv_span - Xh(2);
clear_f = moth.mv_span - Xf(2);
okh = is_valid(Xh, flagh, moth) && clear_h < 0;
okf = is_valid(Xf, flagf, moth) && clear_f >= 0;

if okf && (~okh || Xf(1) >= Xh(1))
    X = Xf;  FM = FMf;  mode = 'foil';
elseif okh
    X = Xh;  FM = FMh;  mode = 'hull';
else
    X = NaN(7,1);  FM = [];  mode = 'none';
end

% If nothing worked, say why (shown in the Main log)
note = '';
if ~(okh || okf)
    flap = moth.main_flap_ang + moth.wand_gain*(Xf(2) - moth.depth_foil_flying);
    if flagf ~= 0 && flap >= moth.f1_flap_max - 0.01 && Xf(1) < 7
        note = 'too slow to take off: foil needs more flap than the limit';
    elseif flagf ~= 0 && flagh ~= 0
        note = 'no equilibrium found (probably pointing too high or too low, or overpowered)';
    else
        note = 'solution found but not valid (speed, hull depth or leeway out of range)';
    end
end

p.ok    = okh || okf;
p.note  = note;
p.mode  = mode;
p.X     = X;
p.FM    = FM;
p.Xh    = Xh;
p.Xf    = Xf;
p.flagh = flagh;
p.flagf = flagf;
end

function ok = is_valid(X, flag, moth)
% A solution counts when the solver converged and the state is sensible
ok = flag == 0 && all(isfinite(X)) ...
     && X(1) >= 1 ...                          % boat speed [m/s]
     && (moth.mv_span - X(2)) >= -0.16 ...     % hull not deeper than the hull table allows
     && abs(X(5)) <= deg2rad(8);               % leeway
end
