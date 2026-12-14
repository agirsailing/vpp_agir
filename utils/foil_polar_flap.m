function Cl = foil_polar_flap(grid, alpha_deg, flap_deg, Re)
% FOIL_POLAR_FLAP  2D section lift coefficient of a flapped foil from a gridded polar table.
%
%   Cl = foil_polar_flap(grid, alpha_deg, flap_deg, Re)
%
%   grid       struct from make_polar_grid: grid.alpha [deg], grid.flap [deg], grid.Re (vectors)
%              and grid.CL (numel(alpha) x numel(flap) x numel(Re))
%   alpha_deg  angle of attack of the foil (main element) [deg]
%   flap_deg   flap angle in the sign convention of the TABLE [deg]
%              (E393 XFOIL data: negative flap = more lift). The caller converts the sign.
%   Re         Reynolds number
%
% Linear interpolation in alpha, flap and Re. The inputs are clamped to the range of the grid,
% so nothing is extrapolated. The value is a 2D section value: the 3D corrections are done by the caller.

alpha_deg = min(max(alpha_deg, grid.alpha(1)), grid.alpha(end));
flap_deg  = min(max(flap_deg,  grid.flap(1)),  grid.flap(end));
Re        = min(max(Re,        grid.Re(1)),    grid.Re(end));

if numel(grid.Re) == 1                         % one Reynolds number only: 2D table
    Cl = interp2(grid.flap, grid.alpha, grid.CL, flap_deg, alpha_deg, 'linear');
else
    Cl = interpn(grid.alpha, grid.flap, grid.Re, grid.CL, alpha_deg, flap_deg, Re, 'linear');
end
end
