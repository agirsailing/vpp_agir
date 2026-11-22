function [F, M, out] = calc_main_foil(VS, h, heel, theta, delta, FY, moth, env)
% Forces and moments from the main T-foil (vertical strut + horizontal foil).
%
% Inputs
%   VS     [m/s] boat speed
%   h      [m]   depth of the horizontal foil below the free surface = heave, positive DOWN
%   heel   [rad] positive = starboard down
%   theta  [rad] pitch angle, positive = bow up
%   delta  [rad] flap angle, positive = MORE lift (the wand adds flap when the foil goes deeper).
%                If moth.f1_foil.cl_flap is set (grid from make_polar_grid), the 2D lift comes from that flapped table
%                (table flap = moth.f1_foil.flap_sign*delta; for the E393 XFOIL data flap_sign = -1,
%                because there a negative flap gives more lift). Otherwise one degree of flap acts
%                like 1/k_flap degree of foil incidence (Beaver 2.2 for a 30% flap, Eggert 3.0-3.3)
%   FY     [N]   side force the strut must produce (the leeway is solved here)
%   moth, env    structs from get_boat_params and get_env_params
%
% Outputs (earth-aligned axes: x forward, y starboard, z DOWN)
%   F   [N]  [Fx; Fy; Fz]  force on the boat
%   M   [Nm] [Mx; My; Mz]  moment about the boat CG (moth.r_cg)
%                          (Mx + = heel to starboard, My + = bow up)
%   out      struct with diagnostics (angles, coefficients, drag parts)

    rho = env.water.rho;                % [kg/m3]
    g   = env.g;                        % [m/s2]
    q   = 0.5*rho*VS^2;                 % [N/m2] dynamic pressure
    e   = moth.f1_foil.e;               % [-] span efficiency of the horizontal foil
    Cla = 2*pi;                         % [1/rad] 2D lift slope (strut only)

    % Horizontal foil
    S1  = moth.f1_S;                    % [m2] planform area
    c1  = moth.f1_c_mean;               % [m] mean chord
    AR1 = moth.f1_AR;                   % [-] aspect ratio

    % Vertical strut
    cs  = moth.mv_chord;                % [m] chord
    ts  = moth.mv_tc * cs;              % [m] thickness
    sw  = min(max(h,0), moth.mv_span);  % [m] wetted span (vertical depth, heel and pitch are neglected)
    Ss  = sw*cs;                        % [m2] wetted area (one side)
    ARs = moth.strut_AR_factor*sw/cs;   % [-] effective aspect ratio (free surface acts as a mirror)
    es  = moth.strut_e;                 % [-] span efficiency of the strut

    % Points of application relative to the boat CG, rotated into earth-aligned axes
    z_foil = moth.z_hull_bottom + moth.mv_span;
    R_heel  = [1 0 0; 0 cos(heel) -sin(heel); 0 sin(heel) cos(heel)];
    R_pitch = [cos(theta) 0 sin(theta); 0 1 0; -sin(theta) 0 cos(theta)];
    R_boat2earth = R_pitch * R_heel;

    r_foil = R_boat2earth * ([moth.f1_x; 0; z_foil]        - moth.r_cg);
    r_str  = R_boat2earth * ([moth.f1_x; 0; z_foil - sw/2] - moth.r_cg);

    % Horizontal foil: lift and drag
    alpha1   = theta + delta/moth.k_flap;               % [rad] equivalent incidence (flap counts 1/k_flap).
                                                        %       Used for Cd only
                                                        %       when the flapped Cl table is in use.
    foil_wet = h > 0;                                   % foil below the free surface
    use_flap_table = isfield(moth.f1_foil, 'cl_flap') && ~isempty(moth.f1_foil.cl_flap);
    flap_tab = moth.f1_foil.flap_sign*rad2deg(delta);   % [deg] flap angle in the sign convention of the table

    if foil_wet
        Re1 = VS*c1/env.water.nu;                       % [-] Reynolds number of the foil
        [Cl1, Cd1] = foil_polar(moth.f1_foil.data, rad2deg(alpha1), Re1);   % 2D section lift and drag from the table
        if use_flap_table
            % 2D lift of the flapped section (XFOIL), at the real foil angle and flap angle.
            % Cd1 above still comes from the unflapped table at the equivalent incidence (TODO: flapped Cd table).
            Cl1 = foil_polar_flap(moth.f1_foil.cl_flap, rad2deg(theta), flap_tab, Re1);
        end
        CL1 = Cl1/(1+2/(e*AR1));                        % [-] 3D lift (Prandtl correction)
        CL1 = min(max(CL1, -moth.f1_CLmax), moth.f1_CLmax);  % [-] crude stall limit
        L1  = q*S1*CL1;                                 % [N] lift (upwards)

        k0   = g/VS^2;                                  % [1/m] wave number
        CDp1 = Cd1;                                     % [-] section (profile) drag from the table
        CDi1 = CL1^2/(pi*e*AR1);                        % [-] induced drag (Findlay eq. 22)
        CDw1 = 0.5*k0*c1*CL1^2*exp(-2*k0*h);            % [-] wave drag (Findlay eq. 28-29)
    else
        CL1 = 0; L1 = 0;                                % foil out of the water
        CDp1 = 0; CDi1 = 0; CDw1 = 0;
    end
    D1 = q*S1*(CDp1 + CDi1 + CDw1);                     % [N] total foil drag

    % The foil lift is tilted by the heel and gives a side force sin(heel)*L1.
    % The strut only supplies the rest of the required side force.
    FYloc = (FY - sin(heel)*L1)/cos(heel);

    % Vertical strut: side force (sway) and drag
    if sw > 0
        CLs  = FYloc/(q*Ss);                            % [-] required side force coefficient (3D)
        CLas = Cla/(1+2/(es*ARs));                      % [1/rad] 3D lift slope
        leeway = CLs/CLas;                              % [rad] leeway needed
        Cls  = Cla*leeway;                              % [-] 2D section lift
        CDps = 0.008 + 0.01*Cls^2;                      % [-] section drag
        CDis = CLs^2/(pi*es*ARs);                       % [-] induced drag
        Dv   = q*Ss*(CDps + CDis);                      % [N] drag

        if h < moth.mv_span
            Dspray = q*moth.CdSpray*ts^2;               % [N] spray drag (strut pierces the surface)
        else
            Dspray = 0;                                 % hull in the water, no spray
        end
    else
        CLs = NaN; leeway = NaN; Dv = 0; Dspray = 0;    % strut out of the water
    end

    % Forces and moments
    % Lift and drag are defined against the flow, which is horizontal (steady sailing): drag acts along -x
    % and lift is perpendicular to the flow and to the span. So only the heel tilts them, NOT the pitch
    % (pitch only changes the angle of attack). The points of application (r_foil, r_str) do use the full
    % rotation, because they are geometry. Same approach as calc_rudder_foil.
    if isfield(moth, 'f1_forces_follow_pitch') && moth.f1_forces_follow_pitch
        R_F = R_boat2earth;                                      % OLD behaviour (comparison only)
    else
        R_F = R_heel;
    end
    F_foil = R_F*[-D1; 0; -L1];                                  % z down, so lift is negative
    F_str  = R_F*[-(Dv + Dspray); FYloc*(sw > 0); 0];            % no side force if dry
    F = F_foil + F_str;
    M = cross(r_foil, F_foil) + cross(r_str, F_str);

    % Diagnostics
    out.alpha1 = alpha1;
    out.flap_tab = flap_tab;                            % [deg] flap angle as looked up in the table
    out.CL1 = CL1;
    out.leeway = leeway;
    out.CLs = CLs;
    out.L1 = L1;
    out.D = struct('foil_profile', q*S1*CDp1, 'foil_induced', q*S1*CDi1, ...
                   'foil_wave', q*S1*CDw1, 'vertical', Dv, 'spray', Dspray);
    % Feasible: foil in the water and the foil incidence inside its limits. The foil is rigidly mounted
    % (incidence = pitch); the flap range is limited separately (f1_flap_min/max in calc_residuals_Newton).
    % Without the flapped table the k_flap model is used, where the flap counts as incidence.
    if use_flap_table
        aoa_check = theta;
    else
        aoa_check = alpha1;
    end
    out.feasible = foil_wet && aoa_check >= moth.f1_aoa_min*pi/180 ...
        && aoa_check <= moth.f1_aoa_max*pi/180;
end
