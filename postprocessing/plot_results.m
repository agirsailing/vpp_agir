function plot_results(res, moth, env, speed_unit)
% PLOT_RESULTS  All VPP figures from the result struct of collect_results.
%
%   plot_results(res, moth, env, 'kn')     % or 'm/s'
%
% Figures (one curve per true wind speed, same colours everywhere):
%   1. Polar             boat speed vs TWA (button to switch between kn and m/s)
%   2. States            boat speed, foil depth, heel, pitch, leeway, sail AoA, hull clearance, boom angle
%   3. Force & moment    surge, heave, heel and pitch balance per component, one figure per TWS.
%                        The dashed "Sum" line must be ~0: it is a check that the solution is an equilibrium.
%   4. Crew position     where the sailor sits on the wings (top view), coloured by TWA
%   5. Sail coefficients CL and CD vs apparent wind angle
%
% Needs MATLAB R2022a or newer (tiledlayout, polarplot, clim).

if nargin < 4, speed_unit = 'kn'; end
[spd_fac, spd_lbl] = speed_unit_factor(speed_unit, env);

TWS_vec = res.TWS;      % [m/s]
TWA_vec = res.TWA;      % [deg]
nTWS = numel(TWS_vec);

cmap = parula(nTWS + 2);
cmap = cmap(1:nTWS, :);

%--------------------------------------------------------------------------
% 1. Polar plot (boat speed vs TWA, one curve per TWS)
%--------------------------------------------------------------------------
fig_polar = figure('Name','Polar','Color','w','Position',[100 100 800 650]);
h_polar = gobjects(nTWS,1);
for k = 1:nTWS
    h_polar(k) = polarplot(deg2rad(TWA_vec), res.VS(k,:), '-', 'Color', cmap(k,:), 'LineWidth', 2, ...
              'Marker','o', 'MarkerSize', 4, 'MarkerFaceColor', cmap(k,:));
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
title('Velocity prediction polar','FontWeight','bold');

% Rotated radial-axis title, left of the tick labels on the 0 deg line
% (text and position are set by set_polar_unit below)
h_rlabel = text(pax, 0, 0, '', ...
     'Rotation', 90, 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'bottom', 'FontSize', 11, 'Clipping', 'off');

% Keep the results in SI on the figure; the button only changes what is shown
setappdata(fig_polar, 'polar', struct('pax', pax, 'lines', h_polar, 'rlabel', h_rlabel, ...
          'VS_ms', res.VS, 'TWS_ms', TWS_vec, 'env', env));

% Button to switch the polar between knots and m/s
uicontrol(fig_polar, 'Style','pushbutton', 'Units','normalized', ...
          'Position',[0.82 0.02 0.16 0.05], 'FontSize',10, ...
          'Callback', @(src,~) set_polar_unit(ancestor(src,'figure'), ''));
set_polar_unit(fig_polar, speed_unit);

%--------------------------------------------------------------------------
% 2. State variables vs TWA (one curve per TWS, same colours as the polar)
%--------------------------------------------------------------------------
panels = { res.VS*spd_fac,  sprintf('Boat speed [%s]', spd_lbl);
           res.heave,       'Foil depth (+ down) [m]';
           res.heel,        'Heel [deg]';
           res.pitch,       'Pitch [deg]';
           res.leeway,      'Leeway [deg]';
           res.alpha_sail,  'Sail AoA [deg]';
           res.clearance,   'Hull clearance (+ up) [m]';
           res.trim,        'Boom angle [deg]' };

fig = figure('Name','States','Color','w','Position',[100 100 1200 1000]);
tl = tiledlayout(fig, 4, 2, 'TileSpacing','compact', 'Padding','compact');
title(tl, 'Solved state vs true wind angle', 'FontWeight','bold');

for p = 1:size(panels,1)
    ax = nexttile; hold(ax,'on');
    for k = 1:nTWS
        plot(ax, TWA_vec, panels{p,1}(k,:), '-', 'Color', cmap(k,:), 'LineWidth', 1.8, ...
             'DisplayName', tws_label(TWS_vec(k), speed_unit, env));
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

%--------------------------------------------------------------------------
% 3. Force and moment balances (one figure per TWS)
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
% helper: the dashed sum line (should be ~0 at an equilibrium)
pl_sum = @(y) plot(TWA_vec, y, '--', 'Color', col.sum, 'LineWidth', 1.4, 'DisplayName', 'Sum (should be ~0)');

for i = 1:nTWS
    TWS_kn = TWS_vec(i)*env.ms2kn;
    fig = figure('Name', sprintf('Force & Moment Breakdown - TWS %.3g kn', TWS_kn), ...
                 'Color', 'w', 'Position', [100 100 1200 800]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Force and moment balance, TWS = %.3g kn (%.2f m/s)', TWS_kn, TWS_vec(i)), ...
          'FontWeight', 'bold');

    % Surge
    F = res.surge;
    nexttile; hold on;
    pl(F.sail(i,:),   col.sail,   'Sail drive');
    pl(F.wings(i,:),  col.wings,  'Wings drag');
    pl(F.main(i,:),   col.main,   'Main foil drag');
    pl(F.rudder(i,:), col.rudder, 'Rudder drag');
    pl(F.hull(i,:),   col.hull,   'Hull drag');
    pl_sum(F.sail(i,:) + F.wings(i,:) + F.main(i,:) + F.rudder(i,:) + F.hull(i,:));
    set_axes('Surge forces (X)', 'Force [N]', TWA_vec);

    % Heave
    F = res.heave_F;
    nexttile; hold on;
    pl(F.sail(i,:),   col.sail,   'Sail vertical force');
    pl(F.main(i,:),   col.main,   'Main foil lift');
    pl(F.rudder(i,:), col.rudder, 'Rudder elevator lift');
    pl(F.hull(i,:),   col.hull,   'Hull buoyancy');
    pl(F.weight(i,:), col.weight, 'Total weight');
    pl_sum(F.sail(i,:) + F.main(i,:) + F.rudder(i,:) + F.hull(i,:) + F.weight(i,:));
    set_axes('Heave forces (Z, + = down)', 'Force [N]', TWA_vec);

    % Heel moment
    M = res.heel_M;
    nexttile; hold on;
    pl(M.sail(i,:),   col.sail,   'Sail');
    pl(M.main(i,:),   col.main,   'Main foil');
    pl(M.rudder(i,:), col.rudder, 'Rudder');
    pl(M.hull(i,:),   col.hull,   'Hull buoyancy');
    pl(M.crew(i,:),   col.crew,   'Crew weight');
    pl_sum(M.sail(i,:) + M.main(i,:) + M.rudder(i,:) + M.hull(i,:) + M.crew(i,:));
    set_axes('Heeling moments (Mx about boat CG)', 'Moment [Nm]', TWA_vec);

    % Pitch moment
    M = res.pitch_M;
    nexttile; hold on;
    pl(M.sail(i,:),   col.sail,   'Sail');
    pl(M.main(i,:),   col.main,   'Main foil');
    pl(M.rudder(i,:), col.rudder, 'Rudder');
    pl(M.hull(i,:),   col.hull,   'Hull buoyancy');
    pl(M.crew(i,:),   col.crew,   'Crew weight');
    pl_sum(M.sail(i,:) + M.main(i,:) + M.rudder(i,:) + M.hull(i,:) + M.crew(i,:));
    set_axes('Pitching moments (My about boat CG, + = bow up)', 'Moment [Nm]', TWA_vec);
end

%--------------------------------------------------------------------------
% 4. Crew position plot (top view): wing in grey, crew path coloured by TWA
%--------------------------------------------------------------------------
figure('Name','Crew position','Color','w');
nc = ceil(sqrt(nTWS));  nr = ceil(nTWS/nc);
tl = tiledlayout(nr, nc, 'TileSpacing','compact', 'Padding','compact');

yw   = moth.wings.y_edge;                 % wing half-span
ylim_crew = -moth.crew.y_foiling;         % crew limit (windward side)
yext = max(yw, ylim_crew) + 0.2;          % axis half-width, leaves room outside the wing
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
    yy = res.y_crew(i,:);  xx = res.x_crew(i,:);  cc = TWA_vec;
    surface([yy;yy], [xx;xx], zeros(2,numel(yy)), [cc;cc], ...
            'FaceColor','none','EdgeColor','interp','LineWidth',4);

    colormap(turbo); clim([min(TWA_vec) max(TWA_vec)]);
    xlim([-yext yext]);  ylim([x0-0.1 x1+0.1]);
    xlabel('y [m]  (- = windward)'); ylabel('x [m]  (bow up)');
    title(tws_label(TWS_vec(i), speed_unit, env));
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'TWA [deg]';
title(tl, 'Crew position relative to the wing (top view)');

%--------------------------------------------------------------------------
% 5. Sail aerodynamics vs AWA (one subplot per TWS)
%--------------------------------------------------------------------------
awa_deg_all = res.sail.awa;
min_awa = min(awa_deg_all(:), [], 'omitnan');
max_awa = max(awa_deg_all(:), [], 'omitnan');
if min_awa == max_awa, min_awa = min_awa - 1; max_awa = max_awa + 1; end

figure('Name', 'Sail Aerodynamics Grid', 'Color', 'w', 'Position', [100 100 1200 800]);
tl = tiledlayout('flow', 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Sail Aerodynamic Coefficients vs Apparent Wind Angle', 'FontWeight', 'bold', 'FontSize', 12);

for k = 1:nTWS
    ax = nexttile;
    hold(ax, 'on');

    plot(ax, awa_deg_all(k,:), res.sail.CL(k,:), 'o-', 'Color', cmap(k,:), ...
         'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'C_L (Lift)');
    plot(ax, awa_deg_all(k,:), res.sail.CD(k,:), 's--', 'Color', cmap(k,:), ...
         'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'C_D (Drag)');

    grid(ax, 'on');
    set(ax, 'Box', 'on', 'FontSize', 9, 'GridAlpha', 0.15, ...
        'XLim', [min_awa max_awa], 'YLim', [0 1.6]);
    ylabel(ax, 'Coefficient');
    xlabel(ax, 'AWA [deg]');
    title(ax, tws_label(TWS_vec(k), speed_unit, env), 'Color', cmap(k,:), 'FontWeight', 'bold');

    if k == 1
        legend(ax, 'Location', 'best');
    end
end
end

%% Local functions
function s = tws_label(TWS_ms, unit, env)
% legend/title text for one wind speed, e.g. 'TWS = 10 kn'
[fac, lbl] = speed_unit_factor(unit, env);
s = sprintf('TWS = %.4g %s', round(TWS_ms*fac, 2), lbl);
end

function set_polar_unit(fig, unit)
% Show the polar in 'kn' or 'm/s'. An empty unit switches to the other one.
d = getappdata(fig, 'polar');
if isempty(unit)
    if strcmp(getappdata(fig, 'polar_unit'), 'kn'), unit = 'm/s'; else, unit = 'kn'; end
end
[fac, lbl] = speed_unit_factor(unit, d.env);

for k = 1:numel(d.lines)
    d.lines(k).RData = d.VS_ms(k,:) * fac;
    d.lines(k).DisplayName = tws_label(d.TWS_ms(k), unit, d.env);
end

% Radial limit: at least 15 m/s, rounded up to a multiple of 5 in the shown unit
vmax = max([15, d.VS_ms(:).'], [], 'omitnan');
rmax = ceil(vmax*fac/5)*5;
rlim(d.pax, [0 rmax]);
lg = legend(d.pax, 'Location','eastoutside'); lg.Box = 'off';

d.rlabel.String   = sprintf('Boat speed [%s]', lbl);
d.rlabel.Position = [deg2rad(-9), 0.5*rmax, 0];

btn = findobj(fig, 'Type','uicontrol', 'Style','pushbutton');
if strcmp(unit, 'kn'), other = 'm/s'; else, other = 'kn'; end
set(btn, 'String', sprintf('Show in %s', other));
setappdata(fig, 'polar_unit', unit);
end

function set_axes(ttl, yl, TWA_vec)
% common formatting of the force/moment axes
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