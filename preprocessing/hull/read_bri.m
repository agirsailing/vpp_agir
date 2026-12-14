function hull = read_bri(fname)
% READ_BRI  Read a hull scan in Britfair (.bri) offset format.
%
%   hull = read_bri('kayak.bri')
%
% A bare file name is looked up in preprocessing/hull/HullGeometries/; a full path is used as is.
%
% File format (text, whitespace separated):
%   line 1        hull name
%   line 2        (ignored)
%   then for each section:
%     n  flag  x      header: n offset points follow; x = section position [m].
%                     x <= -999 means "continue the previous section" (knuckle): its n points
%                     are appended, the first of them repeating the last point already read.
%     y  z            n lines with the offsets of one half of the section [m] (y >= 0, z up)
%     k  [a b]        trailer: one number, followed by two more if it is not zero (not used)
%   the list ends with a header whose n <= 0 (or at the end of the file).
%
% Output struct (same layout as used by make_preCalcHull and get_boat_params)
%   hull.name
%   hull.ns            number of sections
%   hull.np(k)         number of points of closed section k (2*n_half + 1)
%   hull.x, .y, .z     [max(np) x ns] closed section outlines: the half-section from the file,
%                      a point on the centreline at the height of its last point, then the
%                      mirrored half (y -> -y) in reverse order. Unused entries are 0.

if ~any(fname == '/' | fname == '\')
    fname = fullfile(fileparts(mfilename('fullpath')), 'HullGeometries', fname);
end
txt = fileread(fname);
lines = regexp(txt, '\r?\n', 'split');
hull.name = strtrim(lines{1});
v = sscanf(strjoin(lines(3:end), ' '), '%f');   % every number after the two header lines

halves = {};      % half-section offsets [y z] per section
xs = [];          % section positions
i = 1;
while i + 2 <= numel(v) && v(i) > 0
    n = v(i);  xsec = v(i+2);  i = i + 3;
    yz = reshape(v(i:i+2*n-1), 2, n).';  i = i + 2*n;
    if xsec > -999                                  % new section
        halves{end+1} = yz; %#ok<AGROW>
        xs(end+1) = xsec; %#ok<AGROW>
    else                                            % continuation: skip the repeated first point
        halves{end} = [halves{end}; yz(2:end,:)];
    end
    k = v(i);  i = i + 1;                           % trailer
    if k ~= 0, i = i + 2; end
end

hull.ns = numel(halves);
nh = cellfun(@(h) size(h,1), halves);
hull.np = 2*nh + 1;
[hull.x, hull.y, hull.z] = deal(zeros(max(hull.np), hull.ns));
for k = 1:hull.ns
    y = halves{k}(:,1);  z = halves{k}(:,2);
    m = hull.np(k);
    hull.y(1:m,k) = [y; 0; -flipud(y)];
    hull.z(1:m,k) = [z; z(end); flipud(z)];
    hull.x(1:m,k) = xs(k);
end
end