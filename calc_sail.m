function [FA, CEA, alfa_vec, trim, C] = calc_sail(moth, env, alpha_sail, VS, tws, twa, phi, theta)
% CALC_SAIL  Aerodynamic force of the sail.
%
%   [FA, CEA, alfa_vec, trim, C] = calc_sail(moth, env, alpha_sail, VS, tws, twa, phi, theta)
%
% INPUTS
%   moth       struct from get_boat_params()
%   env        struct from get_env_params()
%   alpha_sail [rad]   wanted sail angle of attack (from get_controls), >= 0
%   VS         [m/s]   boat speed
%   tws        [m/s]   true wind speed AT THE SAIL (no wind gradient is modelled)
%   twa        [rad]   true wind angle (0 = dead upwind). twa > 0: wind from port, twa < 0: wind from starboard
%   phi        [rad]   heel angle, positive = starboard down (default 0)
%   theta      [rad]   pitch angle, positive = bow up (default 0)
%
% OUTPUTS
%   FA        [N]   force [Fx; Fy; Fz] in earth-aligned axes (x forward, y starboard, z DOWN).
%                   The side force pushes to leeward (Fy > 0 for wind from port).
%   CEA       [m]   height of the sail centre of effort above the deck (+ up). Not used by the VPP.
%   alfa_vec  [rad] angle of attack the sail really gets (after the boom limits), 0..pi
%   trim      [rad] boom angle from the centreline, + = boom to STARBOARD (leeward for wind from port).
%                   Always on the leeward side, |trim| between moth.sail.trim_min and moth.sail.trim_max.
%   C         [CL; CD; awa]  lift and drag coefficient and apparent wind angle [rad]
%
% MODEL
%   - Effective wind in the heeled and pitched sail plane (Hansen; Bogle eq. 34-35).
%   - Boom: on the leeward side, from trim_min (cannot be sheeted in further) to trim_max
%     (+-90 deg, like a normal boat). When the wind comes from aft the boom stops at trim_max and the
%     sail gets a large angle of attack: alpha = |awa_eff| - trim_max, up to 90 deg dead downwind.
%   - Attached flow (alpha below the stall): CL linear in alpha up to sail.CLmax, CD = CD0 + induced drag.
%   - Separated flow (wind from aft): flat plate, the force is normal to the sail,
%         CN = sail.CN90*sin(alpha),  CL = CN*cos(alpha),  CD = CD0 + CN*sin(alpha)
%     so at alpha = 90 deg (dead downwind, boom at 90) there is no lift and CD = CD0 + sail.CN90.
%   - Between the stall angle alpha_s = sail.CLmax/CLa and alpha_s + sail.stall_width the two models are
%     blended smoothly (cosine weight), so the forces have no jump for the Newton solver.
%     Below alpha_s the result is exactly the attached-flow model (all upwind and reaching points).
%   - e0, CD0, sail.CN90 and sail.stall_width are estimates: TUNE them.

if nargin < 7 || isempty(phi),   phi   = 0; end
if nargin < 8 || isempty(theta), theta = 0; end

%% 1) Apparent wind from the velocity triangle (horizontal plane)
aws = sqrt(tws^2 + VS^2 - 2*tws*VS*cos(pi - twa));   % [m/s]
awa = atan2(tws * sin(twa), tws * cos(twa) + VS);    % [rad] -pi..pi, + = from port

%% 2) Effective wind in the heeled and pitched sail plane
num = sin(awa)*cos(phi) - cos(awa)*sin(phi)*sin(theta);
den = cos(awa)*cos(theta);
awa_eff = atan2(num, den);                            % [rad] -pi..pi
V_eff   = aws*hypot(num, den);

side = sign(awa_eff);                                 % +1 wind from port (boom to starboard), -1 from starboard
if side == 0, side = 1; end                           % dead upwind: pick a side
b    = abs(awa_eff);                                  % [rad] apparent wind angle on the leeward tack, 0..pi

%% 3) Boom angle and angle of attack (boom always on the leeward side, trim_min .. trim_max)
trim_abs = b - alpha_sail;                                        % wanted boom angle
trim_abs = min(max(trim_abs, moth.sail.trim_min), moth.sail.trim_max);      % sheeted in to trim_min, out to trim_max
alpha    = max(b - trim_abs, 0);                                  % [rad] angle of attack the sail really gets
trim     = side*trim_abs;
alfa_vec = alpha;

%% 4) Lift and drag coefficients
A   = moth.sail.S;                     % [m^2]
AR  = moth.sail.b^2 / A;               % [-]
a0  = 2*pi;                            % [1/rad] thin-aerofoil 2D lift slope
e0  = 0.85;                            % [-] span efficiency  -- TUNE
CD0 = 0.008;                           % [-] parasitic drag   -- TUNE
CLa = a0 / (1 + a0/(pi*e0*AR));        % [1/rad] 3D lift slope

% attached flow
CL_att = min(CLa*alpha, moth.sail.CLmax);
CD_att = CD0 + CL_att^2/(pi*e0*AR);

% flat plate (separated flow)
CN    = moth.sail.CN90*sin(alpha);     % [-] normal force coefficient
CL_fp = CN*cos(alpha);
CD_fp = CD0 + CN*sin(alpha);

% blend: 0 below the stall angle, 1 above alpha_s + stall width (smooth cosine step)
alpha_s = moth.sail.CLmax/CLa;                                   % [rad] stall angle of the linear model
t = min(max((alpha - alpha_s)/moth.sail.stall_width, 0), 1);
w = 0.5 - 0.5*cos(pi*t);                                         % [-] weight of the flat plate
CL = (1 - w)*CL_att + w*CL_fp;
CD = (1 - w)*CD_att + w*CD_fp;

q_eff = 0.5 * env.air.rho * V_eff^2;   % [Pa]
L = q_eff * A * CL;                    % [N] lift, perpendicular to the effective wind
D = q_eff * A * CD;                    % [N] drag, along the effective wind

%% 5) Resolve in the heeled boat plane (x forward, y starboard), then tilt into earth-aligned axes
F_D  = L*sin(b) - D*cos(b);            % [N] driving force, + forward (wind from aft: drag drives the boat)
F_SF = L*cos(b) + D*sin(b);            % [N] side force, + to leeward

R_heel  = [1 0 0; 0 cos(phi) -sin(phi); 0 sin(phi) cos(phi)];
R_pitch = [cos(theta) 0 sin(theta); 0 1 0; -sin(theta) 0 cos(theta)];
FA = R_pitch * R_heel * [F_D; side*F_SF; 0];

CEA = -moth.sail.z_CE;                 % [m] height above deck (z is + down)
C   = [CL; CD; awa];

end
