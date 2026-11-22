function moth = get_boat_params()
% GET_BOAT_PARAMS  All boat parameters and tunable settings of the VPP.
%
% Axes: origin = stern of the hull on deck, x forward, y starboard, z DOWN (deck at z = 0).
% Everything above the deck therefore has a NEGATIVE z. See CONVENTIONS.md for the signs
% of heave, heel, pitch and leeway.
% All moments are taken about the BOAT CG (moth.r_cg). The sailor is a separate weight force.

    moth.name = 'Gungnir';
    env = get_env_params();

    %% Mass and crew
    moth.m_boat      = 55;      % [kg] boat mass (a standard Moth is ~30 kg, keep 55 only if that is the real boat)
    moth.m_sailor    = 75;      % [kg]
    moth.m_tot       = moth.m_boat + moth.m_sailor;
    moth.weight_tot  = moth.m_tot * env.g;   % [N]

    moth.x_crew      = 1.500;   % [m] start value of the sailor's fore-aft position (solved by the VPP)
    moth.z_crew      = -0.6;    % [m] sailor CG height (above deck = negative)
    moth.y_crew_mid  = 0.0;     % [m] sailor on the centreline (s = 0)
    moth.crew_hike_out = 0.3;   % [m] sailor CG outside the wing edge when fully hiked (Findlay & Turnock: 0.3)

    %% Boat CG (boat only, sailor excluded): reference point for all moments
    moth.x_cg = 1.770;          % [m]
    moth.y_cg = 0.00;           % [m]
    moth.z_cg = -0.30;          % [m] above deck = negative
    moth.r_cg = [moth.x_cg; moth.y_cg; moth.z_cg];

    %% Hull
    moth.L_wl          = 3.325;           % [m] waterline length
    moth.k_hull        = 0.0;             % [-] hull form factor k, used as (1+k). DSYHS convention: 0
    moth.z_hull_bottom = 0.25;            % [m] deck to hull bottom (z down)
    moth.preCalc       = 'preCalcHull.mat'; % precalculated resistance/displacement table (make_preCalcHull.m)

    %% Struts: effective aspect ratio of a surface piercing strut (the free surface acts as a mirror)
    % Used for BOTH the main strut and the rudder strut.
    moth.strut_AR_factor = 1.5;   % [-] AR_eff = factor * wetted_span/chord (Hoerner: 1.5-2). TUNE
    moth.strut_e         = 0.6;   % [-] span efficiency of the strut (Eggert: ~0.6). TUNE
    moth.CdSpray         = 0.35;  % [-] strut wave+spray drag, D = q*CdSpray*t^2 (Beaver: 0.26-0.38)

    %% Foil polar table (CL, CD as function of alpha and Re)
    % TODO: regenerate on one common alpha/Re grid, with a NACA 0012 table for the strut.
    foil_table = readtable("DATA_NACA2008.csv");

    %% Main vertical (strut)
    moth.mv_profile  = 'NACA0012';
    moth.mv_span     = 1.000;       % [m] hull bottom to main foil
    moth.mv_chord    = 0.115;       % [m] chord
    moth.mv_tc       = 0.12;        % [-] thickness ratio

    %% Main horizontal foil
    moth.f1_profile  = 'E393';      % lift: Foils_data/DATA_main_foil_Cl.csv (XFOIL, with flap)
    moth.f1_planform = 'ellipse';   % 'ellipse' or 'trapezoid'
    moth.f1_x        = 1.900;       % [m] centre of effort
    moth.f1_span     = 1.100;       % [m]
    moth.f1_c_root   = 0.160;       % [m] max chord
    moth.f1_c_tip    = NaN;         % [m] not used for an elliptical planform
    moth.f1_tc       = 0.12;        % [-] thickness ratio
    moth.f1_aoa_min  = -3;          % [deg] feasible foil incidence (rigid mount: incidence = pitch)
    moth.f1_aoa_max  = 6;           % [deg]
    moth.f1_CLmax    = 1.2;         % [-] 3D lift limit of the foil (crude stall limit). TUNE
    moth.f1_flap_min = deg2rad(-10);% [rad] physical minimum flap angle
    moth.f1_flap_max = deg2rad(15); % [rad] physical maximum flap angle
    moth.k_flap      = 3.0;         % [-] flap degrees needed for 1 degree of foil incidence (Beaver 2.2, Eggert 3.0-3.3)

    moth.f1_S      = foil_area(moth.f1_planform, moth.f1_span, moth.f1_c_root, moth.f1_c_tip);  % [m^2]
    moth.f1_AR     = moth.f1_span^2 / moth.f1_S;      % [-]
    moth.f1_c_mean = moth.f1_S / moth.f1_span;        % [m]

    moth.CLs_max   = 0.9;   % [-] strut lift coefficient the sailor accepts before easing the sail. TUNE

    %% Rudder vertical (strut)
    moth.rv_profile  = 'NACA0012';
    moth.rv_span     = 1.100;       % [m] hull bottom to rudder elevator
    moth.rv_chord    = 0.15;        % [m]
    moth.rv_tc       = 0.12;        % [-]
    moth.rv_sections = [0.0, 0.00,         moth.rv_chord;
                        0.0, moth.rv_span, moth.rv_chord]';     % [y, z, chord] strut

    %% Rudder horizontal foil (elevator)
    moth.f2_profile  = 'NACA0008';
    moth.f2_planform = 'trapezoid'; % 'ellipse' or 'trapezoid'
    moth.f2_x        = 0.000;       % [m] centre of effort
    moth.f2_span     = 0.600;       % [m]
    moth.f2_c_root   = 0.120;       % [m]
    moth.f2_c_tip    = 0.08;        % [m]
    moth.f2_tc       = 0.08;        % [-]
    moth.f2_sections = [-moth.f2_span/2, moth.rv_span, moth.f2_c_tip;
                         0.0,            moth.rv_span, moth.f2_c_root;
                         moth.f2_span/2, moth.rv_span, moth.f2_c_tip]';   % [y, z, chord]
    moth.f2_S        = foil_area(moth.f2_planform, moth.f2_span, moth.f2_c_root, moth.f2_c_tip);  % [m^2]

    % Polar table and aspect-ratio settings handed to calc_rudder_foil
    % Main foil polar: put YOUR main foil table (alpha, Re, CL, CD) in the file below.
    % Until it exists the rudder table is used, which is NOT the right foil.
    main_table_file = "DATA_main_foil.csv";
    if isfile(main_table_file)
        main_table = readtable(main_table_file);
    else
        warning('get_boat_params:mainfoil', '%s not found, the main foil uses the rudder table (TODO).', main_table_file);
        main_table = foil_table;
    end
    moth.f1_foil = struct('data', main_table, 'e', 0.85);   % e = span efficiency of the horizontal foil

    % Main foil lift with flap: XFOIL table for the Eppler 393 on a regular grid (alpha, Re, flap, CL),
    % made from the XFLR5 export Eppler_393_Cl.csv with Foils_data/xflr5_flap_to_grid.py.
    % Sign: in the table a NEGATIVE flap gives more lift (lift in -z). In the code delta > 0 gives more lift,
    % so table flap = flap_sign*delta with flap_sign = -1.
    % Table range: flap -11..+5 deg, alpha -5..20 deg (step 0.5), Re 390000 and 720000 (clamped outside).
    % Set cl_flap = [] to go back to the k_flap model.
    cl_flap_file = "DATA_main_foil_Cl.csv";
    if isfile(cl_flap_file) || exist(cl_flap_file, 'file')
        moth.f1_foil.cl_flap = make_polar_grid(readtable(cl_flap_file));   % 3D grid for interpn, built once
    else
        warning('get_boat_params:mainfoilCl', '%s not found, the main foil uses the k_flap model.', cl_flap_file);
        moth.f1_foil.cl_flap = [];
    end
    moth.f1_foil.flap_sign = -1;                            % [-] table flap = flap_sign*delta
    moth.f1_forces_follow_pitch = false;   % false: foil lift/drag tilt with heel only (correct). true: old behaviour
                                           %        (also tilted by pitch), only to compare, see tests/diag_vpp_compare.m

    moth.f2_foil = struct('data', foil_table, 'AR_factor', 1.0,                  'e', 0.85);
    moth.rv_foil = struct('data', foil_table, 'AR_factor', moth.strut_AR_factor, 'e', moth.strut_e);

    %% Ride height
    moth.depth_foil_flying = 0.18;  % [m] main foil depth below the surface when foiling (= heave)

    %% Rig / sail
    moth.S_sail      = 8.25;        % [m^2] Mach2 sail
    moth.b_sail      = 5.1;         % [m] sail span (AR = b^2/S)
    moth.z_CE_sail   = -2.317;      % [m] sail centre of effort, negative = above deck
    moth.x_CE_sail   = moth.x_cg;   % [m] TODO: set from the CAD (mast position). Now at the CG.
    moth.CLmax_sail  = 1.5;         % [-]
    moth.alpha_sail_max = deg2rad(23);   % [rad] max sail AoA (stall onset / trim limit). TUNE
    moth.alpha_sail_min = deg2rad(0.5);  % [rad] fully depowered
    moth.trim_min    = deg2rad(2);  % [rad] boom cannot go inboard of this angle from the centreline. TUNE (0-5 deg)
    moth.trim_max    = deg2rad(90); % [rad] boom cannot go further out than this (each side). TUNE (shrouds)
    moth.sail_CN90   = 1.2;         % [-] flat plate normal force coefficient at 90 deg (wind from aft). TUNE (~1.1-1.3)
    moth.sail_stall_width = deg2rad(15); % [rad] blend from attached flow to flat plate above the stall angle. TUNE

    %% Wings and windage (air drag of everything except the sail)
    moth.numberOfWingbars = 2;       % [-]
    moth.wingbarSpan_m    = 2.18712; % [m] from the CAD, tip to tip
    moth.wingbarDepth_m   = 0.050;   % [m] from the CAD
    moth.S_wings_m2  = moth.numberOfWingbars * moth.wingbarSpan_m * moth.wingbarDepth_m;
    moth.y_wing_edge = moth.wingbarSpan_m/2; % [m] wing edge from centreline
    moth.wings_CD    = 1.20;         % [-] drag coefficient of the wingbars (cross flow)
    moth.CdA_body    = 0.40;         % [m^2] sailor + hull + hardware (Beaver Table 3: total CdA ~0.65 m^2). TUNE
    moth.wing_length = 1.05;         % [m] length of the wingbars in x
    moth.wing_x_pos  = 0.75;         % [m] x of the aft end of the wingbars

    % Crew lateral position when fully hiked: sitting on the windward (port, -y) wing edge
    moth.y_crew_foiling = -(moth.y_wing_edge + moth.crew_hike_out);   % [m]

    %% Control settings
    moth.s_min = 0;      % [-] control s: 0 = sailor on the centreline (never to leeward)
    moth.s_max = 2;      % [-] control s: 1 = fully hiked with full-power sail, 2 = also fully eased
    moth.main_flap_ang = 0.0;   % [rad] flap angle of the main foil at the target height
    moth.wand_gain     = 0.8;   % [rad/m] flap change per metre of heave error (wand "gearing")
    moth.rudder_rake   = 0.0;   % [rad] rudder foil rake
    moth.rudder_follows_flow = false; % false: rudder fixed at 0 deg, so the main strut AND the rudder strut share the side
                                      %        force at the same leeway (gives leeway of about 1-2 deg). Default.
                                      % true:  the helm keeps the rudder strut at zero angle of attack, so only the main
                                      %        strut carries side force (gives 4-6 deg leeway, too much).

    %% Heel and pitch targets
    moth.heel_target_foiling = deg2rad(-20);  % [rad] windward heel when foiling (negative = windward)
    moth.heel_target_disp    = deg2rad(0);    % [rad] upright when hull-borne
    moth.heel_target         = moth.heel_target_foiling;  % overwritten by solve_point for each TWA
    moth.pitch_target        = deg2rad(0);    % [rad] flat hull trim (positive = bow up)

end

function S = foil_area(planform, span, c_root, c_tip)
% Planform area of a horizontal foil
    switch lower(planform)
        case 'ellipse'
            S = pi/4*span*c_root;               % [m^2] ellipse, c_root = max chord
        case 'trapezoid'
            S = span*(c_root + c_tip)/2;        % [m^2] straight-tapered
        otherwise
            error('get_boat_params:planform', 'Unknown planform "%s".', planform);
    end
end
