%----------------------------------------------------------------
% MAIN  Velocity prediction for the Moth: sweep TWS and TWA, then plot.
% Conventions (axes, signs) are in CONVENTIONS.md. All parameters are in get_boat_params.m.
%----------------------------------------------------------------
clear
close all
addpath(genpath(fileparts(mfilename('fullpath'))));

env  = get_env_params();
moth = get_boat_params();

TWS_vec = 2:2:12;      % [m/s] True wind speeds
TWA_vec = 0:5:180;       % [deg] True wind angles (the solver finds no solution outside about 40-150 deg for now)
TWS_vec = [2,5,8];
nTWS = length(TWS_vec);
nTWA = length(TWA_vec);

%----------------------------------------------------------------
% Solve every point
% solve_point tries a hull-borne and a foiling start and keeps the fastest valid one.
% The hull-borne attempt starts from the solution of the previous TWA.
%----------------------------------------------------------------
for i = 1:nTWS
    TWS = TWS_vec(i);
    fprintf('\n====================================\n');
    fprintf('Wind speed: %g m/s\n', TWS);
    Xh0 = [max(TWS*0.5,1.5); moth.main_strut.span + 0.10; 0; 0; deg2rad(-2); 1; moth.crew.x];

    for j = 1:nTWA
        p = solve_point(env, moth, TWS, deg2rad(TWA_vec(j)), Xh0);
        if p.flagh == 0, Xh0 = p.Xh; end
        pts(i,j) = p; %#ok<SAGROW>

        if p.ok
            fprintf('  TWA %3d deg... VS = %5.2f m/s (%s)\n', TWA_vec(j), p.X(1), p.mode);
        else
            fprintf('  TWA %3d deg... no valid solution (flags %d/%d): %s\n', TWA_vec(j), p.flagh, p.flagf, p.note);
        end
    end
end

%----------------------------------------------------------------
% Collect the results in matrices [nTWS x nTWA], NaN where there is no solution
%----------------------------------------------------------------
collect = @(f) arrayfun(@(p) pick(p, f), pts);

VS_res     = collect(@(p) p.X(1));              % surge speed [m/s]
heave_res  = collect(@(p) p.X(2));              % foil depth below the surface, + down [m]
clear_res  = collect(@(p) moth.main_strut.span - p.X(2)); % hull clearance, + up [m]
heel_res   = collect(@(p) rad2deg(p.X(3)));     % heel [deg]
pitch_res  = collect(@(p) rad2deg(p.X(4)));     % pitch [deg]
leeway_res = collect(@(p) rad2deg(p.X(5)));     % leeway [deg]
x_crew_res = collect(@(p) p.X(7));              % x crew position [m]
y_crew_res = collect(@(p) p.FM.y_crew);         % y crew position [m]
alpha_res  = collect(@(p) rad2deg(p.FM.alpha_sail));   % sail angle of attack [deg]
trim_res   = collect(@(p) rad2deg(abs(p.FM.trim_sail)));   % boom angle from the centreline [deg]

% Surge forces [N]
surge_sail_res   = collect(@(p) p.FM.surge_sail);
surge_wings_res  = collect(@(p) p.FM.surge_wings);
surge_hull_res   = collect(@(p) p.FM.surge_hull);
surge_main_res   = collect(@(p) p.FM.surge_main_f);
surge_rudder_res = collect(@(p) p.FM.surge_rudder_f);

% Heave forces [N]
heave_sail_res   = collect(@(p) p.FM.heave_sail);
heave_hull_res   = collect(@(p) p.FM.heave_hull_float);
heave_main_res   = collect(@(p) p.FM.heave_main_f);
heave_rudder_res = collect(@(p) p.FM.heave_rudder_f);
heave_weight_res = collect(@(p) p.FM.heave_hull_weight);

% Heel moments [Nm]
heel_sail_res    = collect(@(p) p.FM.heel_sail);
heel_main_res    = collect(@(p) p.FM.heel_main_f);
heel_rudder_res  = collect(@(p) p.FM.heel_rudder_f);
heel_crew_res    = collect(@(p) p.FM.heel_crew);
heel_hull_res    = collect(@(p) p.FM.heel_hull);

% Pitch moments [Nm]
pitch_sail_res   = collect(@(p) p.FM.pitch_sail);
pitch_hull_res   = collect(@(p) p.FM.pitch_hull);
pitch_main_res   = collect(@(p) p.FM.pitch_main_f);
pitch_rudder_res = collect(@(p) p.FM.pitch_rudder_f);
pitch_crew_res   = collect(@(p) p.FM.pitch_crew);

% Sail aerodynamics
sail_CL_res      = collect(@(p) p.FM.sail_CL);
sail_CD_res      = collect(@(p) p.FM.sail_CD);
sail_awa_res     = collect(@(p) p.FM.AppWinAng);   % [rad]

if ~any(~isnan(VS_res(:))), error('No valid solution found at all'); end

%%
%--------------------------------------------------------------------------
% Polar plot (boat speed vs TWA, one curve per TWS)
%--------------------------------------------------------------------------
cmap = parula(nTWS + 2);
cmap = cmap(1:nTWS, :);

figure('Name','Polar','Color','w','Position',[100 100 800 650]);
for k = 1:nTWS
    polarplot(deg2rad(TWA_vec), VS_res(k,:), '-', 'Color', cmap(k,:), 'LineWidth', 2, ...
              'Marker','o', 'MarkerSize', 4, 'MarkerFaceColor', cmap(k,:), ...
              'DisplayName', sprintf('TWS = %g m/s', TWS_vec(k)));
    hold on
end
pax = gca;
pax.ThetaZeroLocation = 'top';
pax.ThetaDir = 'clockwise';
pax.ThetaTick = 0:30:180;
pax.RAxisLocation = 0;
pax.GridAlpha = 0.2;
pax.FontSize = 10;
thetalim([0 180]);
rlim([0 max(15, ceil(max(VS_res(:),[],'omitnan')))]);
title('Velocity prediction polar','FontWeight','bold');
lg = legend('Location','eastoutside'); lg.Box = 'off';

% Rotated radial-axis title, left of the tick labels on the 0 deg line
drawnow;
rmax = pax.RLim(2);
text(pax, deg2rad(-9), 0.5*rmax, 'Boat speed [m/s]', ...
     'Rotation', 90, 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'bottom', 'FontSize', 11, 'Clipping', 'off');

%%
%--------------------------------------------------------------------------
% State variables vs TWA (one curve per TWS, same colours as the polar)
%--------------------------------------------------------------------------
panels = { VS_res,     'Boat speed [m/s]';
           heave_res,  'Foil depth (+ down) [m]';
           heel_res,   'Heel [deg]';
           pitch_res,  'Pitch [deg]';
           leeway_res, 'Leeway [deg]';
           alpha_res,  'Sail AoA [deg]';
           clear_res,  'Hull clearance (+ up) [m]';
           trim_res,   'Boom angle [deg]' };

fig = figure('Name','States','Color','w','Position',[100 100 1200 1000]);
tl = tiledlayout(fig, 4, 2, 'TileSpacing','compact', 'Padding','compact');
title(tl, 'Solved state vs true wind angle', 'FontWeight','bold');

for p = 1:size(panels,1)
    ax = nexttile; hold(ax,'on');
    for k = 1:nTWS
        plot(ax, TWA_vec, panels{p,1}(k,:), '-', 'Color', cmap(k,:), 'LineWidth', 1.8, ...
             'DisplayName', sprintf('TWS = %g m/s', TWS_vec(k)));
    end
    grid(ax,'on');
    set(ax, 'Box','on', 'FontSize',10, 'GridAlpha',0.15, 'LineWidth',0.8, ...
            'XLim',[min(TWA_vec) max(TWA_vec)]);
    ylabel(ax, panels{p,2});
    if p > 6, xlabel(ax, 'TWA [deg]'); end
    if p == 4, ylim(ax, [-1 1]); end
end

% one shared legend on the right
lg = legend(ax, 'Location','eastoutside'); lg.Layout.Tile = 'east'; lg.Box = 'off';

%%
%--------------------------------------------------------------------------
% Force and moment balances (one figure per TWS)
%--------------------------------------------------------------------------
col.sail   = [0.00 0.45 0.74];
col.main   = [0.85 0.33 0.10];
col.rudder = [0.49 0.18 0.56];
col.hull   = [0.30 0.75 0.93];
col.crew   = [0.47 0.67 0.19];
col.wings  = [0.93 0.69 0.13];
col.weight = [0.40 0.40 0.40];
col.sum    = [0 0 0];
lw = 1.8;

% helper: plot one series with consistent style
pl = @(y, c, name) plot(TWA_vec, y, '-', 'Color', c, 'LineWidth', lw, 'DisplayName', name);

% helper: common axes formatting
fmt = @(ttl, yl) set_axes(ttl, yl, TWA_vec);

for i = 1:nTWS
    curr_tws_kn = TWS_vec(i) * env.ms2kn;

    fig = figure('Name', sprintf('Force & Moment Breakdown - TWS %.1f kn', curr_tws_kn), ...
                 'Color', 'w', 'Position', [100 100 1200 800]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Force and moment balance, TWS = %g m/s (%.1f kn)', TWS_vec(i), curr_tws_kn), ...
          'FontWeight', 'bold');

    % 1. Surge
    nexttile; hold on;
    pl(surge_sail_res(i,:),   col.sail,   'Sail drive');
    pl(surge_wings_res(i,:),  col.wings,  'Wings drag');
    pl(surge_main_res(i,:),   col.main,   'Main foil drag');
    pl(surge_rudder_res(i,:), col.rudder, 'Rudder drag');
    pl(surge_hull_res(i,:),   col.hull,   'Hull drag');
    s_surge = surge_sail_res(i,:) + surge_wings_res(i,:) + surge_main_res(i,:) ...
            + surge_rudder_res(i,:) + surge_hull_res(i,:);
    plot(TWA_vec, s_surge, '--', 'Color', col.sum, 'LineWidth', 1.4, 'DisplayName', 'Sum (should be ~0)');
    fmt('Surge forces (X)', 'Force [N]');

    % 2. Heave
    nexttile; hold on;
    pl(heave_sail_res(i,:),   col.sail,   'Sail vertical force');
    pl(heave_main_res(i,:),   col.main,   'Main foil lift');
    pl(heave_rudder_res(i,:), col.rudder, 'Rudder elevator lift');
    pl(heave_hull_res(i,:),   col.hull,   'Hull buoyancy');
    pl(heave_weight_res(i,:), col.weight, 'Total weight');
    s_heave = heave_sail_res(i,:) + heave_main_res(i,:) + heave_rudder_res(i,:) ...
            + heave_hull_res(i,:) + heave_weight_res(i,:);
    plot(TWA_vec, s_heave, '--', 'Color', col.sum, 'LineWidth', 1.4, 'DisplayName', 'Sum (should be ~0)');
    fmt('Heave forces (Z, + = down)', 'Force [N]');

    % 3. Heel moment
    nexttile; hold on;
    pl(heel_sail_res(i,:),   col.sail,   'Sail');
    pl(heel_main_res(i,:),   col.main,   'Main foil');
    pl(heel_rudder_res(i,:), col.rudder, 'Rudder');
    pl(heel_hull_res(i,:),   col.hull,   'Hull buoyancy');
    pl(heel_crew_res(i,:),   col.crew,   'Crew weight');
    s_heel = heel_sail_res(i,:) + heel_main_res(i,:) + heel_rudder_res(i,:) ...
           + heel_hull_res(i,:) + heel_crew_res(i,:);
    plot(TWA_vec, s_heel, '--', 'Color', col.sum, 'LineWidth', 1.4, 'DisplayName', 'Sum (should be ~0)');
    fmt('Heeling moments (Mx about boat CG)', 'Moment [Nm]');

    % 4. Pitch moment
    nexttile; hold on;
    pl(pitch_sail_res(i,:),   col.sail,   'Sail');
    pl(pitch_main_res(i,:),   col.main,   'Main foil');
    pl(pitch_rudder_res(i,:), col.rudder, 'Rudder');
    pl(pitch_hull_res(i,:),   col.hull,   'Hull buoyancy');
    pl(pitch_crew_res(i,:),   col.crew,   'Crew weight');
    s_pitch = pitch_sail_res(i,:) + pitch_main_res(i,:) + pitch_rudder_res(i,:) ...
            + pitch_hull_res(i,:) + pitch_crew_res(i,:);
    plot(TWA_vec, s_pitch, '--', 'Color', col.sum, 'LineWidth', 1.4, 'DisplayName', 'Sum (should be ~0)');
    fmt('Pitching moments (My about boat CG, + = bow up)', 'Moment [Nm]');
end

%%
%--------------------------------------------------------------------------
% Crew position plot (top view): wing in grey, crew path coloured by TWA
%--------------------------------------------------------------------------
figure('Name','Crew position','Color','w');
nc = ceil(sqrt(nTWS));  nr = ceil(nTWS/nc);
tl = tiledlayout(nr, nc, 'TileSpacing','compact', 'Padding','compact');

yw   = moth.wings.y_edge;                 % wing half-span
ylim_crew = -moth.crew.y_foiling;        % crew limit (windward side)
yext = max(yw, ylim_crew) + 0.2;         % axis half-width, leaves room outside the wing
x0 = moth.wings.x_aft;
x1 = x0 + moth.wings.length;

for i = 1:nTWS
    nexttile; hold on; axis equal; box on;

    % Wing area in grey
    patch([-yw yw yw -yw], [x0 x0 x1 x1], [0.80 0.80 0.80], ...
          'EdgeColor',[0.4 0.4 0.4], 'LineWidth',1);
    plot([0 0],[x0 x1],'k:');                                      % centreline

    % Region the solver allows the crew to move in
    rectangle('Position',[-ylim_crew, x0, ylim_crew, moth.wings.length], ...
              'EdgeColor',[0.3 0.3 0.3],'LineStyle','--');

    % Trajectory coloured by TWA
    yy = y_crew_res(i,:);  xx = x_crew_res(i,:);  cc = TWA_vec;
    surface([yy;yy], [xx;xx], zeros(2,numel(yy)), [cc;cc], ...
            'FaceColor','none','EdgeColor','interp','LineWidth',4);

    colormap(turbo); clim([min(TWA_vec) max(TWA_vec)]);
    xlim([-yext yext]);  ylim([x0-0.1 x1+0.1]);
    xlabel('y [m]  (- = windward)'); ylabel('x [m]  (bow up)');
    title(sprintf('TWS = %g m/s', TWS_vec(i)));
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'TWA [deg]';
title(tl, 'Crew position relative to the wing (top view)');

%%
% =========================================================================
% Sail aerodynamics vs AWA (one subplot per TWS)
% =========================================================================
awa_deg_all = rad2deg(sail_awa_res);
min_awa = min(awa_deg_all(:), [], 'omitnan');
max_awa = max(awa_deg_all(:), [], 'omitnan');
if min_awa == max_awa, min_awa = min_awa - 1; max_awa = max_awa + 1; end

figure('Name', 'Sail Aerodynamics Grid', 'Color', 'w', 'Position', [100 100 1200 800]);
tl = tiledlayout('flow', 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Sail Aerodynamic Coefficients vs Apparent Wind Angle', 'FontWeight', 'bold', 'FontSize', 12);

for k = 1:nTWS
    ax = nexttile;
    hold(ax, 'on');

    awa_deg = awa_deg_all(k,:);

    plot(ax, awa_deg, sail_CL_res(k,:), 'o-', 'Color', cmap(k,:), ...
         'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'C_L (Lift)');
    plot(ax, awa_deg, sail_CD_res(k,:), 's--', 'Color', cmap(k,:), ...
         'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'C_D (Drag)');

    grid(ax, 'on');
    set(ax, 'Box', 'on', 'FontSize', 9, 'GridAlpha', 0.15, ...
        'XLim', [min_awa max_awa], 'YLim', [0 1.6]);
    ylabel(ax, 'Coefficient');
    xlabel(ax, 'AWA [deg]');
    title(ax, sprintf('TWS = %g m/s', TWS_vec(k)), 'Color', cmap(k,:), 'FontWeight', 'bold');

    if k == 1
        legend(ax, 'Location', 'best');
    end
end

%% Local functions (must stay at the end of the script)
function v = pick(p, f)
% value of f(p) if the point has a solution, otherwise NaN
if p.ok, v = f(p); else, v = NaN; end
end

function set_axes(ttl, yl, TWA_vec)
ax = gca;
yline(ax, 0, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
grid(ax, 'on');
set(ax, 'Box', 'on', 'FontSize', 10, 'GridAlpha', 0.15, 'LineWidth', 0.8, ...
        'XLim', [min(TWA_vec) max(TWA_vec)]);
xlabel(ax, 'TWA [deg]');
ylabel(ax, yl);
title(ax, ttl, 'FontWeight', 'bold');
lg = legend(ax, 'Location', 'eastoutside');
lg.Box = 'off';
lg.FontSize = 9;
end


