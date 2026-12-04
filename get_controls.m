function [y_crew, alpha_sail] = get_controls(s, moth)
% Converts the control variable s into where the sailor sits sideways (y_crew)
% and the sail angle of attack (alpha_sail).
%
%   control.s_min .. 1 : hiking.     s = 0 sailor on the centreline, s = 1 fully hiked to windward
%   1 .. 2     : depowering. s = 1 sail at full power (sail.alpha_max),
%                            s = 2 sail fully eased (sail.alpha_min)
% Example: s = 0.5 puts the sailor halfway out with the sail at full power,
%          s = 1.5 has the sailor fully hiked and the sail halfway between max and min.

s1 = min(max(s, moth.control.s_min), 1);   % hiking fraction
s2 = min(max(s - 1, 0), 1);        % depowering fraction

% linear interpolation between the centreline and the full-hike position
y_crew     = moth.crew.y_mid + s1*(moth.crew.y_foiling - moth.crew.y_mid);

% linear interpolation between full power and fully eased
alpha_sail = moth.sail.alpha_max - s2*(moth.sail.alpha_max - moth.sail.alpha_min);

end
