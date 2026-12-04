function grid = make_polar_grid(tbl)
% MAKE_POLAR_GRID  Turn a gridded polar table (columns alpha, Re, flap, CL) into a 3D array for interpn.
%
%   grid = make_polar_grid(readtable("data/foils/DATA_main_foil_Cl.csv"))
%
%   grid.alpha, grid.flap, grid.Re  sorted unique values [deg, deg, -] (column vectors)
%   grid.CL                         numel(alpha) x numel(flap) x numel(Re)
%
% The table must hold every (alpha, flap, Re) combination exactly once
% (preprocessing/foils/xflr5_flap_to_grid.m writes it like that). Row order does not matter.

[grid.alpha, ~, ia] = unique(tbl.alpha);
[grid.flap,  ~, jf] = unique(tbl.flap);
[grid.Re,    ~, kr] = unique(tbl.Re);

n = [numel(grid.alpha), numel(grid.flap), numel(grid.Re)];
if height(tbl) ~= prod(n)
    error('make_polar_grid:incomplete', ...
          'table has %d rows, a full grid needs %d (alpha %d x flap %d x Re %d)', height(tbl), prod(n), n);
end

grid.CL = NaN(n);
grid.CL(sub2ind(n, ia, jf, kr)) = tbl.CL;
if any(isnan(grid.CL(:)))
    error('make_polar_grid:duplicates', 'table has duplicate (alpha, flap, Re) rows');
end
end
