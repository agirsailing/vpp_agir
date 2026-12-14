function xflr5_flap_to_grid(src, dst, alpha_min, alpha_max, alpha_step)
% XFLR5_FLAP_TO_GRID  Convert an XFLR5/XFOIL flap-sweep export into a regular polar grid.
%
%   xflr5_flap_to_grid(src, dst)
%   xflr5_flap_to_grid(src, dst, alpha_min, alpha_max, alpha_step)
%
%   src   XFLR5 export: column blocks of (AoA, Cl), with a 'reynolds' row and a 'flap angle' row
%         at the top, e.g. 'data/foils/Eppler_393_Cl_xflr5.csv'
%   dst   output file with one row per (alpha, Re, flap) and the columns alpha, Re, flap, CL,
%         e.g. 'data/foils/DATA_main_foil_Cl.csv' (read by get_boat_params -> make_polar_grid)
%   alpha_min, alpha_max, alpha_step  [deg] common alpha grid (default -5, 20, 0.5)
%
% Every polar is resampled onto the common alpha grid: linear inside the data, the end value
% is held outside it (no extrapolation). XFOIL skips the angles where it does not converge, so
% the held points are listed in the command window: check them before using the table.
%
% Pre-processing only, the VPP does not call this function. Run it again after a new XFLR5 export.

if nargin < 3
    alpha_min = -5;  alpha_max = 20;  alpha_step = 0.5;
end

% Read the file as text: the export mixes text and numbers and has empty cells
lines = regexp(fileread(src), '\r?\n', 'split');
lines = lines(~cellfun(@isempty, strtrim(lines)) | (1:numel(lines)) <= 4);   % keep the 4 header rows
cells = cellfun(@(s) strsplit(s, ',', 'CollapseDelimiters', false), lines, 'UniformOutput', false);
num   = @(s) str2double(strtrim(s));

res = cells{1};   % 'reynolds' row: Re in the Cl column of each block
flp = cells{2};   % 'flap angle' row
data = cells(5:end);

% Collect the polars: one per (flap, Re)
polars = struct('flap', {}, 'Re', {}, 'pts', {});
for c = 2:numel(res)
    Re = num(res{c});
    if isnan(Re), continue, end                % empty cell or the 'reynolds' label
    if Re < 10, Re = Re*1e6; end               % XFLR5 polar names give Re in millions (Re0.390)
    fl = num(flp{c});

    pts = zeros(0, 2);
    for r = 1:numel(data)
        row = data{r};
        if numel(row) < c, continue, end
        a = num(row{c-1});  cl = num(row{c});  % AoA is in the column left of Cl
        if ~isnan(a) && ~isnan(cl)
            pts(end+1, :) = [a, cl]; %#ok<AGROW>
        end
    end
    pts = unique(pts, 'rows');                 % sorted by alpha, exact duplicates removed
    [~, k] = unique(pts(:,1), 'first');        % one value per alpha
    polars(end+1) = struct('flap', fl, 'Re', Re, 'pts', pts(k,:)); %#ok<AGROW>
end
if isempty(polars)
    error('xflr5_flap_to_grid:empty', 'No polars found in %s.', src);
end

% Sort the polars by flap, then Re
[~, order] = sortrows([[polars.flap]', [polars.Re]']);
polars = polars(order);

% Resample onto the common alpha grid
alphas = round((alpha_min:alpha_step:alpha_max)'*1e6)/1e6;
na  = numel(alphas);
out = zeros(numel(polars)*na, 4);
held = {};
for p = 1:numel(polars)
    al = polars(p).pts(:,1);  cl = polars(p).pts(:,2);
    if numel(al) == 1
        CL = repmat(cl, na, 1);
    else
        CL = interp1(al, cl, min(max(alphas, al(1)), al(end)), 'linear');   % hold the end values
    end
    CL = round(CL*1e6)/1e6;
    out((p-1)*na + (1:na), :) = [alphas, repmat(polars(p).Re, na, 1), repmat(polars(p).flap, na, 1), CL];

    h = alphas(alphas < al(1) | alphas > al(end));
    if ~isempty(h)
        held(end+1, :) = {polars(p).flap, polars(p).Re, h}; %#ok<AGROW>
    end
end

% Write the grid
fid = fopen(dst, 'w');
if fid < 0
    error('xflr5_flap_to_grid:write', 'Cannot write %s.', dst);
end
fprintf(fid, 'alpha,Re,flap,CL\n');
fprintf(fid, '%.10g,%d,%.10g,%.10g\n', out');
fclose(fid);

% Summary
Fs = unique([polars.flap]);  Rs = unique([polars.Re]);  tf = {'false', 'true'};
fprintf('%d polars: flap %g..%g (%d), Re [%s], alpha %g..%g step %g (%d) -> %d rows (complete grid: %s)\n', ...
    numel(polars), Fs(1), Fs(end), numel(Fs), strjoin(arrayfun(@(r) sprintf('%d', r), Rs, 'UniformOutput', false), ', '), ...
    alpha_min, alpha_max, alpha_step, na, size(out,1), tf{1 + (size(out,1) == numel(Fs)*numel(Rs)*na)});
for i = 1:size(held, 1)
    h = held{i,3};
    fprintf('  flap %5g Re %d: no data at alpha %g..%g, end value held (%d pts)\n', ...
        held{i,1}, held{i,2}, h(1), h(end), numel(h));
end
end
