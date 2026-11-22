function [FH, Moments, alfa_vec] = calc_rudder_foil(surge, z_wl, heel, pitch, leeway, rake, rudder_angle, sections_yzc, env, foil)
% Force and moment of a rudder foil (vertical strut or horizontal elevator), panel method.
%
% Inputs
%   surge        [m/s] boat speed
%   z_wl         [m]   z of the WATERLINE in the hull frame (z down from the hull bottom).
%                      This is the hull clearance: positive when the hull is above the water,
%                      negative when it is in the water. Panels with z > z_wl are wet.
%                      (It is NOT the heave of the boat.)
%   heel         [rad] positive = starboard down
%   pitch        [rad] positive = bow up
%   leeway       [rad] positive = heading rotated to starboard of the track = drifting to PORT.
%                      Drifting to leeward with the wind from port is NEGATIVE leeway and gives
%                      a side force to port (-y).
%   rake         [rad] rake of the rudder foil, positive = blade tip aft
%   rudder_angle [rad] helm angle
%   sections_yzc [3xN] [y; z; chord] of the foil sections in the hull frame
%   env                struct with the water properties
%   foil               struct with
%                        .data       polar table (alpha [deg], Re, CL, CD)
%                        .AR_factor  1 for the elevator, ~1.5 for a surface piercing strut
%                        .e          span efficiency
%
% Outputs (earth-aligned axes: x forward, y starboard, z DOWN)
%   FH       [N]   force [Fx; Fy; Fz]
%   Moments  [Nm]  moment about the attachment point (origin of the panel coordinates)
%   alfa_vec [rad] angle of attack of every wet panel
%
% Assumptions
%   - All panels have zero built-in angle of attack (they lie in the x-z or x-y plane).
%   - Lift acts at the panel centre. Panel areas are coarse.
%   - Lift and drag come from the polar table (foil_polar) with a lifting-line correction.

q = 0.5*env.water.rho*surge^2;   % [N/m2] dynamic pressure

% Cut the wet part of the foil
[Ywet,Zwet] = cut_wet_sections(sections_yzc(1,:), sections_yzc(2,:), z_wl);
sections_yzc = [Ywet; Zwet; sections_yzc(3,end-length(Ywet)+1:end)];
sections_yzc = sections_yzc';
npanels = length(sections_yzc(:,1)) - 1;   % number of wet panels

% Foil out of the water
if npanels < 1
    FH = [0; 0; 0];  Moments = [0; 0; 0];  alfa_vec = [];
    return
end

% Rotation of the foil: leeway, then rake and rudder angle in the foil frame, then heel and pitch
c1 = cos(heel);   s1 = sin(heel);
c2 = cos(pitch);  s2 = sin(pitch);
c3 = cos(leeway); s3 = sin(leeway);
c4 = cos(rake);   s4 = sin(rake);
c5 = cos(rudder_angle); s5 = sin(rudder_angle);

Tx       = [1 0 0; 0 c1 -s1; 0 s1 c1];     % heel
Ty_pitch = [c2 0 s2; 0 1 0; -s2 0 c2];      % pitch
Tz_leeway = [c3 -s3 0; s3 c3 0; 0 0 1];     % leeway
Ty_rake   = [c4 0 s4; 0 1 0; -s4 0 c4];     % rake
Tz_rudder = [c5 -s5 0; s5 c5 0; 0 0 1];     % helm angle
T = Ty_pitch*Tx*Tz_leeway*Ty_rake*Tz_rudder;   % total rotation (the order matters)

% Panel geometry: loop over the wet panels
foil_length = 0;   % [m] wetted span
for ipanel = 1:npanels
    % panel corners (x = +-chord/2, y, z) rotated into earth-aligned axes
    nw  = T*[ sections_yzc(ipanel,3)/2;   sections_yzc(ipanel,1);   sections_yzc(ipanel,2)];
    ne  = T*[-sections_yzc(ipanel,3)/2;   sections_yzc(ipanel,1);   sections_yzc(ipanel,2)];
    sw  = T*[ sections_yzc(ipanel+1,3)/2; sections_yzc(ipanel+1,1); sections_yzc(ipanel+1,2)];
    se  = T*[-sections_yzc(ipanel+1,3)/2; sections_yzc(ipanel+1,1); sections_yzc(ipanel+1,2)];
    mid = (nw+ne+sw+se)/4;                             % panel mid point
    ni  = cross((nw-ne),(sw-nw)); ni = ni/norm(ni);    % panel normal
    A_vec(ipanel)     = norm(cross((nw-ne),(sw-nw)));  % [m2] panel area
    alfa_vec(ipanel)  = -pi/2 + acos(dot([1,0,0],ni)); % [rad] angle of attack
    Ni_vec(:,ipanel)  = ni;
    mid_vec(:,ipanel) = mid;
    foil_length       = foil_length + norm(nw(2:3)-se(2:3));
end

A_tot = sum(A_vec);
AR = foil.AR_factor * foil_length^2 / A_tot;   % [-] effective aspect ratio
e  = foil.e;                                   % [-] span efficiency
c_mean = A_tot / foil_length;                  % [m] mean chord of the wet part
Re = surge*c_mean/env.water.nu;                % [-] Reynolds number

% Lift and drag of every wet panel from the polar table
FH_panels = zeros(3, npanels);
for ipanel = 1:npanels
    [Cl, Cd] = foil_polar(foil.data, alfa_vec(ipanel)*180/pi, Re);   % 2D section values

    CL  = Cl/(1+2/(e*AR));                 % [-] 3D lift
    L   = q*CL*A_vec(ipanel);              % [N] panel lift (in the yz-plane)
    CDi = CL^2/(pi*e*AR);                  % [-] induced drag coefficient
    D   = q*A_vec(ipanel)*(Cd+CDi);        % [N] panel drag

    Ni   = Ni_vec(:,ipanel);
    niyz = [0; Ni(2); Ni(3)];  niyz = niyz/norm(niyz);   % panel normal projected on the yz-plane
    FH_panels(:,ipanel) = niyz*L + [-D; 0; 0];
end

FH = sum(FH_panels, 2);                    % total force

% Moment about the attachment point: sum of r x F over the panels
Fx_ = FH_panels(1,:);  Fy_ = FH_panels(2,:);  Fz_ = FH_panels(3,:);
x_  = mid_vec(1,:);    y_  = mid_vec(2,:);    z_  = mid_vec(3,:);
Moments = [Fz_*y_' - Fy_*z_';
           Fx_*z_' - Fz_*x_';
           Fy_*x_' - Fx_*y_'];
end
