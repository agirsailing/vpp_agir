function res = collect_results(pts, moth, TWS_vec, TWA_vec)
% COLLECT_RESULTS  Turn the solved points into matrices [nTWS x nTWA] for plotting and saving.
%
%   res = collect_results(pts, moth, TWS_vec, TWA_vec)
%
%   pts      struct array [nTWS x nTWA] from solve_point (one element per wind condition)
%   TWS_vec  [m/s] true wind speeds (rows),  TWA_vec [deg] true wind angles (columns)
%
% Every field is NaN where solve_point found no valid solution. Units are SI except angles,
% which are in degrees here (the solver works in radians).
%
%   res.TWS, res.TWA                 the sweep [m/s], [deg]
%   res.ok, res.mode                 solution found (logical), 'foil' / 'hull' / 'none'
%   res.VS                           boat speed [m/s]
%   res.heave, res.clearance         foil depth (+ down) and hull clearance (+ up) [m]
%   res.heel, res.pitch, res.leeway  [deg]
%   res.x_crew, res.y_crew           sailor position [m]
%   res.alpha_sail, res.trim         sail angle of attack and boom angle from the centreline [deg]
%   res.surge.*, res.heave_F.*       force breakdown [N]   (sail, wings, hull, main, rudder, weight)
%   res.heel_M.*, res.pitch_M.*      moment breakdown about the boat CG [Nm]
%   res.sail.CL, .CD, .awa           sail coefficients and apparent wind angle [deg]

collect = @(f) arrayfun(@(p) pick(p, f), pts);

res.TWS  = TWS_vec(:).';
res.TWA  = TWA_vec(:).';
res.ok   = arrayfun(@(p) p.ok, pts);
res.mode = arrayfun(@(p) p.mode, pts, 'UniformOutput', false);

% Solved state
res.VS         = collect(@(p) p.X(1));
res.heave      = collect(@(p) p.X(2));
res.clearance  = collect(@(p) moth.main_strut.span - p.X(2));
res.heel       = collect(@(p) rad2deg(p.X(3)));
res.pitch      = collect(@(p) rad2deg(p.X(4)));
res.leeway     = collect(@(p) rad2deg(p.X(5)));
res.x_crew     = collect(@(p) p.X(7));
res.y_crew     = collect(@(p) p.FM.y_crew);
res.alpha_sail = collect(@(p) rad2deg(p.FM.alpha_sail));
res.trim       = collect(@(p) rad2deg(abs(p.FM.trim_sail)));

% Surge forces [N] (+ forward)
res.surge.sail   = collect(@(p) p.FM.surge_sail);
res.surge.wings  = collect(@(p) p.FM.surge_wings);
res.surge.hull   = collect(@(p) p.FM.surge_hull);
res.surge.main   = collect(@(p) p.FM.surge_main_f);
res.surge.rudder = collect(@(p) p.FM.surge_rudder_f);

% Heave forces [N] (+ down)
res.heave_F.sail   = collect(@(p) p.FM.heave_sail);
res.heave_F.hull   = collect(@(p) p.FM.heave_hull_float);
res.heave_F.main   = collect(@(p) p.FM.heave_main_f);
res.heave_F.rudder = collect(@(p) p.FM.heave_rudder_f);
res.heave_F.weight = collect(@(p) p.FM.heave_hull_weight);

% Heel moments [Nm] (+ starboard down)
res.heel_M.sail   = collect(@(p) p.FM.heel_sail);
res.heel_M.main   = collect(@(p) p.FM.heel_main_f);
res.heel_M.rudder = collect(@(p) p.FM.heel_rudder_f);
res.heel_M.crew   = collect(@(p) p.FM.heel_crew);
res.heel_M.hull   = collect(@(p) p.FM.heel_hull);

% Pitch moments [Nm] (+ bow up)
res.pitch_M.sail   = collect(@(p) p.FM.pitch_sail);
res.pitch_M.hull   = collect(@(p) p.FM.pitch_hull);
res.pitch_M.main   = collect(@(p) p.FM.pitch_main_f);
res.pitch_M.rudder = collect(@(p) p.FM.pitch_rudder_f);
res.pitch_M.crew   = collect(@(p) p.FM.pitch_crew);

% Sail aerodynamics
res.sail.CL  = collect(@(p) p.FM.sail_CL);
res.sail.CD  = collect(@(p) p.FM.sail_CD);
res.sail.awa = collect(@(p) rad2deg(p.FM.AppWinAng));
end

function v = pick(p, f)
% value of f(p) if the point has a solution, otherwise NaN
if p.ok, v = f(p); else, v = NaN; end
end