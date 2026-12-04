function [fac, lbl] = speed_unit_factor(unit, env)
% SPEED_UNIT_FACTOR  Factor that turns m/s into the display unit, and its label.
%
%   [fac, lbl] = speed_unit_factor('kn', env)    % fac = 1.944, lbl = 'kn'
%   [fac, lbl] = speed_unit_factor('m/s', env)   % fac = 1,     lbl = 'm/s'
%
% The solver always works in SI (m/s); this is only used for printing and plotting.
switch unit
    case 'kn',  fac = env.ms2kn; lbl = 'kn';
    case 'm/s', fac = 1;         lbl = 'm/s';
    otherwise,  error('speed_unit must be ''kn'' or ''m/s'', got ''%s''', unit);
end
end