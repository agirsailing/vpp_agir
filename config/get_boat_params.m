function moth = get_boat_params()
% GET_BOAT_PARAMS  All boat parameters and tunable settings of the VPP.
%
% Axes: origin = stern of the hull on deck, x forward, y starboard, z DOWN (deck at z = 0).
% Everything above the deck therefore has a NEGATIVE z. See CONVENTIONS.md for the signs
% of heave, heel, pitch and leeway.
% All moments are taken about the BOAT CG (moth.mass.r_cg). The sailor is a separate weight force.
%
% The parameters are grouped in sub-structs:
%   moth.mass        masses and the boat CG
%   moth.crew        sailor position
%   moth.hull        hull and the precalculated hull table
%   moth.struts      settings shared by the main strut and the rudder strut
%   moth.main_strut  main vertical (strut)
%   moth.main_foil   main horizontal foil (with flap)
%   moth.rudder      rudder vertical (strut)
%   moth.elevator    rudder horizontal foil
%   moth.sail        rig and sail
%   moth.wings       wingbars and windage
%   moth.wand        ride height control (wand -> flap)
%   moth.control     sailor controls and targets (hiking/easing s, heel and pitch targets)
%
% Values marked TUNE are estimates: change them when better data (measurements, CFD, CAD) is available.
% Input files (foil polars, hull table) are found relative to the repository root, so the VPP
% runs from any current folder.

    moth.name = 'Gungnir';
    env = get_env_params();
    root = fileparts(fileparts(mfilename('fullpath')));   % repository root (this file is in config/)
    foil_dir = fullfile(root, 'data', 'foils');

    %% Mass and boat CG (boat only, sailor excluded): reference point for all moments
    moth.mass.boat   = 55;      % [kg] boat mass (a standard Moth is ~30 kg, keep 55 only if that is the real boat)
    moth.mass.sailor = 75;      % [kg]
    moth.mass.total  = moth.mass.boat + moth.mass.sailor;
    moth.mass.weight = moth.mass.total * env.g;   % [N]

    moth.mass.x_cg = 1.770;     % [m]
    moth.mass.y_cg = 0.00;      % [m]
    moth.mass.z_cg = -0.30;     % [m] above deck = negative
    moth.mass.r_cg = [moth.mass.x_cg; moth.mass.y_cg; moth.mass.z_cg];

    %% Crew
    moth.crew.x        = 1.500;   % [m] start value of the sailor's fore-aft position (solved by the VPP)
    moth.crew.z        = -0.6;    % [m] sailor CG height (above deck = negative)
    moth.crew.y_mid    = 0.0;     % [m] sailor on the centreline (s = 0)
    moth.crew.hike_out = 0.3;     % [m] sailor CG outside the wing edge when fully hiked (Findlay & Turnock: 0.3)
    % moth.crew.y_foiling (fully hiked position) is set below, after the wings

    %% Hull
    moth.hull.k       = 0.0;               % [-] hull form factor k, used as (1+k). DSYHS convention: 0
    moth.hull.scan    = 'kayak.bri';       % hull scan (Britfair .bri) in preprocessing/hull/HullGeometries/
    moth.hull.preCalc = fullfile(root, 'data', 'hull', 'preCalcHull.mat'); % resistance/displacement table,
                                           % made from moth.hull.scan by make_preCalcHull

    % [m] transom top (z = 0) to the lowest point of the keel (z down), read from the hull scan.
    % H = 0 in the hull table means this keel point is at the water surface.
    moth.hull.z_bottom = hull_bottom_from_scan(moth.hull.scan);

    %% Struts: effective aspect ratio of a surface piercing strut (the free surface acts as a mirror)
    % Used for BOTH the main strut and the rudder strut.
    moth.struts.AR_factor = 1.5;   % [-] AR_eff = factor * wetted_span/chord (Hoerner: 1.5-2). TUNE
    moth.struts.e         = 0.6;   % [-] span efficiency of the strut (Eggert: ~0.6). TUNE
    moth.struts.CdSpray   = 0.35;  % [-] strut wave+spray drag, D = q*CdSpray*t^2 (Beaver: 0.26-0.38). Main strut only

    %% Foil polar table (CL, CD as function of alpha and Re)
    % TODO: regenerate on one common alpha/Re grid, with a NACA 0012 table for the strut.
    foil_table = readtable(fullfile(foil_dir, 'DATA_NACA2008.csv'));

    %% Main vertical (strut)
    moth.main_strut.span    = 1.000;    % [m] hull bottom to main foil
    moth.main_strut.chord   = 0.115;    % [m] chord
    moth.main_strut.tc      = 0.12;     % [-] thickness ratio
    moth.main_strut.CL_max  = 0.9;      % [-] strut lift coefficient the sailor accepts before easing the sail. TUNE

    %% Main horizontal foil
    moth.main_foil.x        = 1.900;       % [m] centre of effort
    moth.main_foil.span     = 1.100;       % [m]
    moth.main_foil.CLmax    = 1.2;         % [-] 3D lift limit of the foil (crude stall limit). TUNE
    moth.main_foil.flap_min = deg2rad(-10);% [rad] physical minimum flap angle
    moth.main_foil.flap_max = deg2rad(15); % [rad] physical maximum flap angle
    moth.main_foil.k_flap   = 3.0;         % [-] flap degrees needed for 1 degree of foil incidence (Beaver 2.2, Eggert 3.0-3.3)

    moth.main_foil.S        = 0.138;       % [m^2] planform area, measured on the real foil (or from the CAD)
    moth.main_foil.AR     = moth.main_foil.span^2 / moth.main_foil.S;   % [-]
    moth.main_foil.c_mean = moth.main_foil.S / moth.main_foil.span;     % [m]

    % Main foil polar (alpha, Re, CL, CD). The main foil DRAG always comes from this table; the lift
    % comes from it only when the flapped lift table below is missing.
    % TODO: there is no E393 drag table yet, so data/foils/DATA_main_foil.csv does not exist and the
    % NACA table of the rudder is used. Export the E393 polars (with CD) and save them under that name.
    main_table_file = fullfile(foil_dir, 'DATA_main_foil.csv');
    if isfile(main_table_file)
        main_table = readtable(main_table_file);
    else
        warning('get_boat_params:mainfoil', ...
            'data/foils/DATA_main_foil.csv not found: the main foil drag uses the rudder table DATA_NACA2008.csv (TODO).');
        main_table = foil_table;
    end
    
    moth.main_foil.polar = struct('data', main_table, 'e', 0.85);   % e = span efficiency of the horizontal foil

    % Main foil lift with flap: XFOIL table for the Eppler 393 on a regular grid (alpha, Re, flap, CL),
    % made from the XFLR5 export data/foils/Eppler_393_Cl_xflr5.csv with preprocessing/foils/xflr5_flap_to_grid.m.
    % Sign: in the table a NEGATIVE flap gives more lift (lift in -z). In the code delta > 0 gives more lift,
    % so table flap = flap_sign*delta with flap_sign = -1.
    % Table range: flap -11..+5 deg, alpha -5..20 deg (step 0.5), Re 390000 and 720000 (clamped outside).
    % Set cl_flap = [] to go back to the k_flap model.
    cl_flap_file = fullfile(foil_dir, 'DATA_main_foil_Cl.csv');
    if isfile(cl_flap_file)
        moth.main_foil.polar.cl_flap = make_polar_grid(readtable(cl_flap_file));   % 3D grid for interpn, built once
    else
        warning('get_boat_params:mainfoilCl', '%s not found, the main foil uses the k_flap model.', cl_flap_file);
        moth.main_foil.polar.cl_flap = [];
    end
    moth.main_foil.polar.flap_sign = -1;           % [-] table flap = flap_sign*delta

    %% Rudder vertical (strut)
    moth.rudder.span     = 1.45;        % [m] hull bottom to rudder elevator
    moth.rudder.chord    = 0.15;        % [m]
    moth.rudder.sections = [0.0, 0.00,             moth.rudder.chord;
                            0.0, moth.rudder.span, moth.rudder.chord]';   % [y, z, chord] strut
    moth.rudder.z_top    = 0.0;         % [m] top of the rudder vertical at the gantry (z down, z = 0 = transom top)
    moth.rudder.rake     = 0.0;         % [rad] rudder foil rake
    moth.rudder.follows_flow = false;   % false: rudder fixed at 0 deg, so the main strut AND the rudder strut share the side
                                        %        force at the same leeway (gives leeway of about 1-2 deg). Default.
                                        % true:  the helm keeps the rudder strut at zero angle of attack, so only the main
                                        %        strut carries side force (gives 4-6 deg leeway, too much).
    moth.rudder.polar = struct('data', foil_table, 'AR_factor', moth.struts.AR_factor, 'e', moth.struts.e);

    %% Rudder horizontal foil (elevator)
    moth.elevator.x        = 0.000;       % [m] centre of effort (also the x of the rudder attachment)
    moth.elevator.span     = 0.600;       % [m]
    moth.elevator.c_root   = 0.120;       % [m]
    moth.elevator.c_tip    = 0.08;        % [m]
    moth.elevator.sections = [-moth.elevator.span/2, moth.rudder.span, moth.elevator.c_tip;
                               0.0,                  moth.rudder.span, moth.elevator.c_root;
                               moth.elevator.span/2, moth.rudder.span, moth.elevator.c_tip]';   % [y, z, chord]
    moth.elevator.polar    = struct('data', foil_table, 'AR_factor', 1.0, 'e', 0.85);

    %% Rig / sail
    moth.sail.S         = 8.25;          % [m^2] Mach2 sail
    moth.sail.b         = 5.1;           % [m] sail span (AR = b^2/S)
    moth.sail.z_CE      = -2.317;        % [m] sail centre of effort, negative = above deck
    moth.sail.x_CE      = moth.mass.x_cg;% [m] TODO: set from the CAD (mast position). Now at the CG.
    moth.sail.CLmax     = 1.5;           % [-]
    moth.sail.alpha_max = deg2rad(23);   % [rad] max sail AoA (stall onset / trim limit). TUNE
    moth.sail.alpha_min = deg2rad(0.5);  % [rad] fully depowered
    moth.sail.trim_min  = deg2rad(2);    % [rad] boom cannot go inboard of this angle from the centreline. TUNE (0-5 deg)
    moth.sail.trim_max  = deg2rad(90);   % [rad] boom cannot go further out than this (each side). TUNE (shrouds)
    moth.sail.CN90      = 1.2;           % [-] flat plate normal force coefficient at 90 deg (wind from aft). TUNE (~1.1-1.3)
    moth.sail.stall_width = deg2rad(15); % [rad] blend from attached flow to flat plate above the stall angle. TUNE

    %% Wings and windage (air drag of everything except the sail)
    moth.wings.n_bars    = 2;            % [-] number of wingbars
    moth.wings.bar_span  = 2.18712;      % [m] from the CAD, tip to tip
    moth.wings.bar_depth = 0.050;        % [m] from the CAD
    moth.wings.S         = moth.wings.n_bars * moth.wings.bar_span * moth.wings.bar_depth;  % [m^2]
    moth.wings.y_edge    = moth.wings.bar_span/2;  % [m] wing edge from centreline
    moth.wings.CD        = 1.20;         % [-] drag coefficient of the wingbars (cross flow)
    moth.wings.CdA_body  = 0.40;         % [m^2] sailor + hull + hardware (Beaver Table 3: total CdA ~0.65 m^2). TUNE
    moth.wings.length    = 1.05;         % [m] length of the wingbars in x
    moth.wings.x_aft     = 0.75;         % [m] x of the aft end of the wingbars

    % Crew lateral position when fully hiked: sitting on the windward (port, -y) wing edge
    moth.crew.y_foiling = -(moth.wings.y_edge + moth.crew.hike_out);   % [m]

    %% Wand (ride height control)
    moth.wand.depth_target = 0.5;   % [m] main foil depth below the surface when foiling (= heave)
    moth.wand.flap0        = 0.0;   % [rad] flap angle of the main foil at the target depth
    moth.wand.gain         = 0.8;   % [rad/m] flap change per metre of heave error (wand "gearing")

    %% Sailor controls and targets
    moth.control.s_min = 0;      % [-] control s: 0 = sailor on the centreline (never to leeward)
    moth.control.s_max = 2;      % [-] control s: 1 = fully hiked with full-power sail, 2 = also fully eased

    moth.control.heel_target_foiling = deg2rad(-10);  % [rad] windward heel when foiling (negative = windward)
    moth.control.heel_target_disp    = deg2rad(0);    % [rad] upright when hull-borne
    moth.control.heel_target         = moth.control.heel_target_foiling;  % overwritten by solve_point for each TWA
    moth.control.pitch_target        = deg2rad(0);    % [rad] flat hull trim (positive = bow up)
    moth.control.flap_depower_min    = deg2rad(-5);   % [rad] wand flap below which the sailor trims bow down (code sign).
                                                      % -5 deg = end of the E393 flap table. Set to main_foil.flap_min
                                                      % when the table covers code flap -10 deg.
end

function z = hull_bottom_from_scan(brifile)
% Distance from the transom top (boat z = 0) down to the lowest keel point [m],
% from the .bri hull scan. Same assumptions as make_preCalcHull's defaults:
% .bri z up, bow at max x (transom = section with the smallest x).
    ship = read_bri(brifile);
    x = ship.x(1,:);
    [~, iaft] = min(x);                                  % transom section
    z_top_aft = max(ship.z(1:ship.np(iaft), iaft));      % transom top, .bri z (up)
    z_keel = inf;
    for k = 1:ship.ns
        z_keel = min(z_keel, min(ship.z(1:ship.np(k), k)));   % lowest keel point, as make_preCalcHull
    end
    z = z_top_aft - z_keel;
end
