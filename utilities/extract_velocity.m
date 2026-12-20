function [v, t_fine, x_fine, y_fine] = extract_velocity(result, varargin)
% EXTRACT_VELOCITY  Compute tip speed v(t) from an ODE result.
%
% v(t) is the geometric tip speed |d(x,y)/dt| in µm/h.
%
% Usage:
%   [v, t] = extract_velocity(result)
%   [v, t, x, y] = extract_velocity(result, 'resample_dt', 0.01)
%
% Optional name-value pairs:
%   'resample_dt' - uniform time step for output (default: min diff in result.t)
%   'smooth'      - window length (in samples) for moving-average smoothing
%                   (default: 0, no smoothing)

    p = inputParser;
    addParameter(p, 'resample_dt', [], @(x) isempty(x) || isscalar(x));
    addParameter(p, 'smooth',      0,  @isscalar);
    parse(p, varargin{:});

    t = result.t;
    y = result.y;
    x_tip = y(:,1);
    y_tip = y(:,2);

    if isempty(p.Results.resample_dt)
        dt = min(diff(t));
        if isempty(dt) || dt <= 0
            dt = mean(diff(t));
        end
    else
        dt = p.Results.resample_dt;
    end

    t_fine = (t(1):dt:t(end))';
    if numel(t_fine) < 2
        v = zeros(size(t));
        t_fine = t; x_fine = x_tip; y_fine = y_tip;
        return;
    end

    x_fine = interp1(t, x_tip, t_fine, 'pchip');
    y_fine = interp1(t, y_tip, t_fine, 'pchip');

    v = hypot(gradient(x_fine, dt), gradient(y_fine, dt));

    w = p.Results.smooth;
    if w > 1
        k = ones(w, 1) / w;
        v = conv(v, k, 'same');
    end
end
