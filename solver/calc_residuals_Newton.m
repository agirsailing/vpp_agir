function [residuals, FM] = calc_residuals_Newton(state, env, moth, TWS, TWA)
% Residuals of the 7 equilibrium equations of the Moth.
%
% Unknowns (state):  VS, heave, heel, pitch, leeway, s, x_crew
%   VS      [m/s]  boat speed
%   heave   [m]    depth of the main foil below the free surface, positive DOWN
%   heel    [rad]  positive = starboard down
%   pitch   [rad]  positive = bow up
%   leeway  [rad]  see CONVENTIONS.md (negative = drifting to leeward with the wind from port)
%   s       [-]    control: hiking (0..1) and sail easing (1..2), see get_controls
%   x_crew  [m]    fore-aft position of the sailor
%
% Equations: surge force, heave force, heel moment, pitch moment,
%            sway (leeway matches the main strut), s (hiking / depowering), x_crew (trim).
% The last two are "sailor" equations: they say how the sailor uses s and x_crew to reach the
% heel and pitch targets, written as complementarity conditions so that s and x_crew stay
% inside their bounds (see the README, section "The equations").
%
% Outputs
%   residuals  [7x1] all zero at an equilibrium (units: N, N, Nm, Nm, rad, -, -)
%   FM         struct with the force/moment breakdown of every component (for plots)
% Axes: x forward, y starboard, z DOWN. Forces and moments are in earth-aligned axes.
% Moments are taken about the boat CG (moth.mass.r_cg). The sailor is a weight force at (x_crew, y_crew).
% Wind and speeds are measured in the track frame (TWA_eff = TWA - leeway).
% Yaw is not solved (see moth.rudder.follows_flow).

VS     = state(1);
heave  = state(2);
heel   = state(3);
pitch  = state(4);
leeway = state(5);
s      = state(6);
x_crew = state(7);

[y_crew, alpha_sail] = get_controls(s, moth);

H_hull = moth.main_strut.span - heave;   % hull clearance, positive UP. Negative when the hull is in the water.

R_heel  = [1 0 0; 0 cos(heel) -sin(heel); 0 sin(heel) cos(heel)];
R_pitch = [cos(pitch) 0 sin(pitch); 0 1 0; -sin(pitch) 0 cos(pitch)];
R_boat2earth = R_pitch * R_heel;

%--------------------------------------------------------------------------
% Aerodynamics
%--------------------------------------------------------------------------
TWA_eff = TWA - leeway;     % true wind angle relative to the track

% Sail force FA (earth-aligned axes)
[FA, ~, alfa_sail, trim_sail, C] = calc_sail(moth, env, alpha_sail, VS, TWS, TWA_eff, heel, pitch);
FAX = FA(1);
FAY = FA(2);
FAZ = FA(3);

% Air drag of wings, sailor and hull (windage)
% Air velocity relative to the boat: from ahead it moves aft (x < 0); wind from port moves towards starboard (y > 0)
V_air_rel = [-VS - TWS*cos(TWA_eff);
              TWS*sin(TWA_eff);
              0];
[F_wings, ~] = calc_wings(V_air_rel, moth, env);

%--------------------------------------------------------------------------
% Hydrodynamics
%--------------------------------------------------------------------------
% Rudder: either fixed at 0 deg, or turned by the helm to keep the strut at zero angle of attack
if moth.rudder.follows_flow
    rudder_angle = -leeway;
else
    rudder_angle = 0;
end

% Waterline at the rudder in the hull frame. Heave is defined at the main foil, so bow-up pitch
% lowers the stern (1.9 m aft) and the rudder gets deeper.
z_wl = moth.hull.z_bottom - moth.rudder.z_top + H_hull - (moth.main_foil.x - moth.elevator.x)*sin(pitch);

[FH_rudder_H, M_rudder_H, ~] = calc_rudder_foil(VS, z_wl, heel, pitch, leeway, moth.rudder.rake, rudder_angle, moth.elevator.sections, env, moth.elevator.polar);
[FH_rudder_V, M_rudder_V, ~] = calc_rudder_foil(VS, z_wl, heel, pitch, leeway, moth.rudder.rake, rudder_angle, moth.rudder.sections, env, moth.rudder.polar);

FH_rudder = FH_rudder_H + FH_rudder_V;
% The panel coordinates of the rudder start at the hull attachment point (elevator.x, 0, rudder.z_top)
r_rudder = R_boat2earth * ([moth.elevator.x; 0; moth.rudder.z_top] - moth.mass.r_cg);
M_rudder = cross(r_rudder, FH_rudder) + M_rudder_H + M_rudder_V;

% Sail moment about the CG
r_sail = R_boat2earth * ([moth.sail.x_CE; 0; moth.sail.z_CE] - moth.mass.r_cg);
M_sail = cross(r_sail, FA);

% Hull from the precalculated table
[R_hull, V_disp, xB, zB] = calc_hull(VS, H_hull, moth);

% Hull side force from slender body theory (Jones) and the induced drag that goes with it
T_hull  = max(0, -H_hull);                                     % draft [m], 0 when flying
FY_hull = 0.5 * env.water.rho * VS^2 * pi * T_hull^2 * leeway; % [N]
hull_induced_drag = 0.5 * FY_hull * leeway;                    % [N] Di = L*alpha/2

hull_surge = -R_hull - hull_induced_drag;      % [N] resistance acts backwards (-x)
hull_heave = -env.water.rho * env.g * V_disp;  % [N] buoyancy acts upwards (-z)

% Buoyancy acts at the centre of buoyancy (xB, centreline, zB) from the hull table
r_cb = R_boat2earth * ([xB; 0; zB] - moth.mass.r_cg);

M_cb = cross(r_cb, [0; 0; hull_heave]);
hull_roll_mom  = M_cb(1);
hull_pitch_mom = M_cb(2);

% Sailor: weight force at the sailor position (z down, so the weight is positive)
r_crew = R_boat2earth * ([x_crew; y_crew; moth.crew.z] - moth.mass.r_cg);
M_crew = cross(r_crew, [0; 0; moth.mass.sailor*env.g]);

% Wand: the flap angle follows the ride height (more depth -> more flap -> more lift)
dynamic_flap = moth.wand.flap0 + moth.wand.gain*(heave - moth.wand.depth_target);
dynamic_flap = min(max(dynamic_flap, moth.main_foil.flap_min), moth.main_foil.flap_max);

% Main foil: the strut produces the side force that balances sail, windage, rudder and hull
FY_target = -(FAY + F_wings(2) + FH_rudder(2) + FY_hull);
[F_main, M_main, out_main] = calc_main_foil(VS, heave, heel, pitch, dynamic_flap, FY_target, moth, env);

%--------------------------------------------------------------------------
% Equilibrium equations
%--------------------------------------------------------------------------
F_surge = FAX + F_wings(1) + hull_surge + F_main(1) + FH_rudder(1);
F_heave = FAZ + hull_heave + F_main(3) + FH_rudder(3) + moth.mass.weight;

M_heel  = M_sail(1) + hull_roll_mom  + M_main(1) + M_rudder(1) + M_crew(1);
M_pitch = M_sail(2) + hull_pitch_mom + M_main(2) + M_rudder(2) + M_crew(2);

% Sway: the leeway of the boat must equal the leeway the main strut needs
F_sway = leeway - out_main.leeway;

% Heel control (s): more s -> more windward -> heel decreases, so g_s rises with s
g_heel = (moth.control.heel_target - heel) / deg2rad(5);
g_cl   = (moth.main_strut.CL_max - abs(out_main.CLs)) / 0.3;
g_s    = min(g_heel, g_cl);                       % ease the sail if the heel or the strut load requires it
R_s    = max(s - moth.control.s_max, min(s - moth.control.s_min, g_s));   % complementarity with the bounds of s

% Pitch control (x_crew): moving forward lowers the bow, so g_x rises with x_crew.
% Hold pitch_target, unless the wand has no depowering flap left: then move forward (bow down)
% until the flap is back at its limit (same priority logic as g_s for heel).
% The sailor can only move along the wingbars, between x_lo and x_hi.
x_lo = moth.wings.x_aft;
x_hi = moth.wings.x_aft + moth.wings.length;

g_pitch = (moth.control.pitch_target - pitch) / deg2rad(2);
g_flap  = (dynamic_flap - moth.control.flap_depower_min) / deg2rad(1);
g_x     = min(g_pitch, g_flap);

R_x = max(x_crew - x_hi, min(x_crew - x_lo, g_x));

residuals = [F_surge; F_heave; M_heel; M_pitch; F_sway; R_s; R_x];

%--------------------------------------------------------------------------
% Breakdown for plots and debugging
%--------------------------------------------------------------------------
FM.surge_sail     = FAX;
FM.surge_wings    = F_wings(1);
FM.surge_hull     = hull_surge;
FM.surge_main_f   = F_main(1);
FM.surge_rudder_f = FH_rudder(1);

FM.heave_sail        = FAZ;
FM.heave_hull_float  = hull_heave;
FM.heave_main_f      = F_main(3);
FM.heave_rudder_f    = FH_rudder(3);
FM.heave_hull_weight = moth.mass.weight;

FM.heel_sail     = M_sail(1);
FM.heel_hull     = hull_roll_mom;
FM.heel_main_f   = M_main(1);
FM.heel_rudder_f = M_rudder(1);
FM.heel_crew     = M_crew(1);

FM.pitch_sail     = M_sail(2);
FM.pitch_hull     = hull_pitch_mom;
FM.pitch_main_f   = M_main(2);
FM.pitch_rudder_f = M_rudder(2);
FM.pitch_crew     = M_crew(2);

FM.alpha_sail = alfa_sail;   % [rad] angle of attack the sail really gets
FM.trim_sail  = trim_sail;   % [rad] boom angle from the centreline, + = boom to starboard
FM.y_crew     = y_crew;
FM.sail_CL    = C(1);
FM.sail_CD    = C(2);
FM.AppWinAng  = C(3);        % [rad] apparent wind angle

end
