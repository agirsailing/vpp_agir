%----------------------------------------------------------------------------------------------
% MAIN  Velocity prediction program (VPP) for the foiling International Moth.
%
% For every combination of true wind speed (TWS) and true wind angle (TWA) the VPP finds the
% steady sailing state (boat speed, ride height, heel, pitch, leeway, sailor position, sail
% trim) at which all forces and moments on the boat are in balance. The result is a polar
% diagram plus diagnostic figures.
%
% How to run: open MATLAB in any folder and run this script (F5). Change the sweep below.
%   - Boat and tuning parameters:     config/get_boat_params.m
%   - Water and air properties:       config/get_env_params.m
%   - Axes and sign conventions:      CONVENTIONS.md
%   - How everything fits together:   README.md
%----------------------------------------------------------------------------------------------
clear
close all
addpath(genpath(fileparts(mfilename('fullpath'))));

env  = get_env_params();
moth = get_boat_params();

%% 1. Wind conditions to solve
% Wind speeds are given in knots here. Everything inside the solver stays in SI (m/s);
% the conversion happens only at input and when results are shown.
TWS_kn_vec = [4 10 16];   % [kn] true wind speeds (quick run). Full sweep: 4:4:24
TWA_vec    = 0:5:180;     % [deg] true wind angles (no solution outside about 40-150 deg for now)

speed_unit = 'kn';        % unit of the printout and plots: 'kn' or 'm/s' (the polar has a button too)
save_results = true;      % save the results to results/vpp_<date>.mat

TWS_vec = TWS_kn_vec * env.kn2ms;   % [m/s] used by the solver
[spd_fac, spd_lbl] = speed_unit_factor(speed_unit, env);
nTWS = numel(TWS_vec);
nTWA = numel(TWA_vec);

%% 2. Solve every point
% solve_point tries a hull-borne and a foiling start and keeps the fastest valid solution.
% The hull-borne attempt starts from the hull-borne solution of the previous TWA.
for i = 1:nTWS
    TWS = TWS_vec(i);
    fprintf('\n====================================\n');
    fprintf('Wind speed: %g kn (%.2f m/s)\n', TWS_kn_vec(i), TWS);

    % start guess [VS; heave; heel; pitch; leeway; s; x_crew]: slow, hull 0.1 m in the water
    Xh0 = [max(TWS*0.5,1.5); moth.main_strut.span + 0.10; 0; 0; deg2rad(-2); 1; moth.crew.x];

    for j = 1:nTWA
        p = solve_point(env, moth, TWS, deg2rad(TWA_vec(j)), Xh0);
        if p.flagh == 0, Xh0 = p.Xh; end
        pts(i,j) = p; %#ok<SAGROW>

        if p.ok
            fprintf('  TWA %3d deg... VS = %5.2f %s (%s)\n', TWA_vec(j), p.X(1)*spd_fac, spd_lbl, p.mode);
        else
            fprintf('  TWA %3d deg... no valid solution (flags %d/%d): %s\n', TWA_vec(j), p.flagh, p.flagf, p.note);
        end
    end
end

%% 3. Collect the results in matrices [nTWS x nTWA] (NaN where there is no solution)
res = collect_results(pts, moth, TWS_vec, TWA_vec);
if ~any(res.ok(:)), error('No valid solution found at all'); end

if save_results
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    if ~isfolder(out_dir), mkdir(out_dir); end
    out_file = fullfile(out_dir, ['vpp_' datestr(now, 'yyyy-mm-dd_HHMM') '.mat']);
    save(out_file, 'res', 'moth', 'env');
    fprintf('\nResults saved to %s\n', out_file);
end

%% 4. Plots
plot_results(res, moth, env, speed_unit);