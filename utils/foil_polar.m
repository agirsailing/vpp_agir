function [Cl, Cd] = foil_polar(data, alpha_deg, Re)
% FOIL_POLAR  2D lift and drag coefficient of a foil section from a polar table.
%
%   [Cl, Cd] = foil_polar(data, alpha_deg, Re)
%
%   data       table with the columns alpha [deg], Re, CL, CD (e.g. an XFOIL/XFLR5 export read with readtable)
%   alpha_deg  angle of attack [deg]
%   Re         Reynolds number
%
% Re is clamped to the range of the table and interpolated linearly between the two neighbouring
% Reynolds numbers. alpha is clamped to the range of each Re block, so nothing is extrapolated.
% The values are 2D section values: the 3D corrections (aspect ratio, induced drag) are done by the caller.

Rs = unique(data.Re);
Re = min(max(Re, Rs(1)), Rs(end));

if numel(Rs) == 1
    [Cl, Cd] = at_Re(data, Rs(1), alpha_deg);
    return
end

ii = find(Rs <= Re, 1, 'last');
if ii == numel(Rs), ii = ii - 1; end
w = (Re - Rs(ii)) / (Rs(ii+1) - Rs(ii));       % weight of the upper table (0..1)

[Cl1, Cd1] = at_Re(data, Rs(ii),   alpha_deg);
[Cl2, Cd2] = at_Re(data, Rs(ii+1), alpha_deg);
Cl = (1-w)*Cl1 + w*Cl2;
Cd = (1-w)*Cd1 + w*Cd2;
end

function [Cl, Cd] = at_Re(data, Re_i, a)
% polar of one Reynolds number, interpolated in alpha
m = data.Re == Re_i;
[al, k] = sort(data.alpha(m));
CL = data.CL(m);  CL = CL(k);
CD = data.CD(m);  CD = CD(k);
[al, u] = unique(al);  CL = CL(u);  CD = CD(u);
a  = min(max(a, al(1)), al(end));
Cl = interp1(al, CL, a);
Cd = interp1(al, CD, a);
end
