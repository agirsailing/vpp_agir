function s = section_hydrostatics(hull, z_wl)
% SECTION_HYDROSTATICS  Wet properties of every section of an upright hull in calm water.
%
%   s = section_hydrostatics(hull, z_wl)
%
%   hull   struct from read_bri (closed section outlines, z up)
%   z_wl   [m] height of the waterline in the same coordinates as hull.z (a point is wet when z < z_wl)
%
%   s.A      [1 x ns] wet section area [m^2]
%   s.zA     [1 x ns] height of the centroid of the wet area [m] (NaN when dry)
%   s.girth  [1 x ns] wetted girth, the length of the hull outline below the waterline [m]
%   s.bwl    [1 x ns] waterline beam [m]
%
% Each closed section outline is clipped by the half plane z < z_wl (Sutherland-Hodgman);
% the area and centroid follow from the shoelace formula. Edges that lie on the waterline
% (created by the clipping) count for the waterline beam, not for the girth.

ns = hull.ns;
s.A = zeros(1, ns);  s.zA = NaN(1, ns);  s.girth = zeros(1, ns);  s.bwl = zeros(1, ns);

for k = 1:ns
    m = hull.np(k);
    [y, z] = clip_below(hull.y(1:m,k), hull.z(1:m,k), z_wl);
    if numel(y) < 3, continue, end

    % area and centroid (shoelace), independent of the orientation of the outline
    yn = y([2:end 1]);  zn = z([2:end 1]);
    c  = y.*zn - yn.*z;
    A2 = sum(c);                                 % 2 x signed area
    if abs(A2) < eps, continue, end
    s.A(k)  = abs(A2)/2;
    s.zA(k) = sum((z + zn).*c) / (3*A2);

    % girth: all edges except those on the waterline; beam: extent of the points on the waterline
    on_wl = abs(z - z_wl) < 1e-12;
    on_wl_edge = on_wl & on_wl([2:end 1]);
    len = hypot(yn - y, zn - z);
    s.girth(k) = sum(len(~on_wl_edge));
    if any(on_wl)
        s.bwl(k) = max(y(on_wl)) - min(y(on_wl));
    end
end
end

function [yc, zc] = clip_below(y, z, z_wl)
% Keep the part of the closed polygon (y, z) with z < z_wl.
n = numel(y);
yc = zeros(0,1);  zc = zeros(0,1);
for i = 1:n
    j = mod(i, n) + 1;                           % next vertex (wraps around)
    in_i = z(i) < z_wl;  in_j = z(j) < z_wl;
    if in_i
        yc(end+1,1) = y(i);  zc(end+1,1) = z(i); %#ok<AGROW>
    end
    if in_i ~= in_j                              % edge crosses the waterline
        t = (z_wl - z(i)) / (z(j) - z(i));
        yc(end+1,1) = y(i) + t*(y(j) - y(i));  zc(end+1,1) = z_wl; %#ok<AGROW>
    end
end
end