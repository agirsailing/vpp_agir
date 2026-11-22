function [Ywet,Zwet] = cut_wet_sections(Y,Z,H)
% Keep only the wet part of a foil.
%   Y, Z : foil section coordinates in the hull frame (z DOWN from the hull bottom)
%   H    : z of the waterline in the same frame (= hull clearance, + when the hull is above the water)
% A point is wet when Z > H. Needs line_X_line (Helper_functions).
%
% Note: the waterline is horizontal in the hull frame, so heel and pitch are not included.

wet_points = Z > H;   % 1 = in water, 0 = in air

if ~any(wet_points)          % foil completely out of the water
    Ywet = []; Zwet = [];
    return
end

n = [];
m = [];

for k = 2:length(wet_points)
    if wet_points(k) == wet_points(k-1)
        continue;
    end
    new_point = line_X_line([Y(k),Z(k)],[Y(k-1),Z(k-1)],[-100,H],[100,H]);
    if wet_points(k-1)==0 && wet_points(k)==1        % foil enters the water
        Y(k-1) = new_point(1);
        Z(k-1) = new_point(2);
        n = k-1;
    elseif wet_points(k)==0 && wet_points(k-1)==1    % foil leaves the water
        Y(k) = new_point(1);
        Z(k) = new_point(2);
        m = k;
    end
end

if isempty(n)   % the foil never enters the water: it starts wet
    n = 1;
end
if isempty(m)   % the foil never leaves the water: it ends wet
    m = length(Y);
end

Ywet = Y(n:m);
Zwet = Z(n:m);

end
