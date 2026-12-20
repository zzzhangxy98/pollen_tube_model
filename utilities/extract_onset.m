function [t_onset, info] = extract_onset(t, signal, varargin)
% EXTRACT_ONSET  Find onset time of a rising signal.
%
% t_onset = extract_onset(t, signal) returns the first time at which
% signal(t) reaches `threshold_frac * max(signal)`. Default threshold_frac = 0.05.
%
% Optional name-value pairs:
%   'threshold_frac'  - fraction of max to trigger (default 0.05)
%   'threshold_abs'   - absolute threshold (overrides threshold_frac if given)
%   'min_t'           - earliest sample time for the threshold test (default 0).
%                       Interpolation can use the preceding sample.
%   'baseline'        - value to subtract before thresholding (default 0)
%   'reference_time'  - reference time t_ref used to normalise the onset lag
%                       (e.g. ovule maturation time). Default: 0.
%   'tau_diff'        - diffusion time constant used to normalise the lag.
%                       Default: 1 (unitless).
%
% info struct returns:
%   .max_value          - max(signal) after baseline subtraction
%   .threshold_value    - the effective threshold
%   .rise_time_10_90    - time from 10% to 90% of max (rise-rate proxy)
%   .lag_from_ref       - t_onset - reference_time
%   .normalized_lag     - lag_from_ref / tau_diff
%   .is_delayed_strict  - normalized_lag > 1 and rise_time_10_90 < 0.3 * lag_from_ref
%   .is_slow_rate       - rise_time_10_90 > 0.5 * tau_diff
%
% Figure S12B uses the first crossing of 5% of each trajectory's peak.

    p = inputParser;
    addParameter(p, 'threshold_frac', 0.05, @isscalar);
    addParameter(p, 'threshold_abs',  [],   @(x) isempty(x) || isscalar(x));
    addParameter(p, 'min_t',          0,    @isscalar);
    addParameter(p, 'baseline',       0,    @isscalar);
    addParameter(p, 'reference_time', 0,    @isscalar);
    addParameter(p, 'tau_diff',       1,    @(x) isscalar(x) && x > 0);
    parse(p, varargin{:});

    s = signal(:) - p.Results.baseline;
    [s_max, ~] = max(s);

    if ~isempty(p.Results.threshold_abs)
        thr = p.Results.threshold_abs;
    else
        thr = p.Results.threshold_frac * s_max;
    end

    idx = find(s >= thr & t(:) >= p.Results.min_t, 1, 'first');
    if isempty(idx)
        t_onset = NaN;
    elseif idx == 1
        t_onset = t(1);
    else
        % linear interpolation between t(idx-1) and t(idx)
        s0 = s(idx-1);  s1 = s(idx);
        t0 = t(idx-1);  t1 = t(idx);
        if s1 == s0
            t_onset = t1;
        else
            t_onset = t0 + (thr - s0) * (t1 - t0) / (s1 - s0);
        end
    end

    % 10-90 rise time
    t10 = first_crossing(t, s, 0.10 * s_max);
    t90 = first_crossing(t, s, 0.90 * s_max);
    rise = NaN;
    if ~isnan(t10) && ~isnan(t90)
        rise = t90 - t10;
    end

    info.max_value       = s_max;
    info.threshold_value = thr;
    info.rise_time_10_90 = rise;

    % Lag relative to an external reference (e.g. ovule maturation time).
    t_ref = p.Results.reference_time;
    tau   = p.Results.tau_diff;
    if isnan(t_onset)
        info.lag_from_ref     = NaN;
        info.normalized_lag   = NaN;
        info.is_delayed_strict = false;
        info.is_slow_rate      = false;
    else
        info.lag_from_ref   = t_onset - t_ref;
        info.normalized_lag = info.lag_from_ref / tau;
        info.is_delayed_strict = ...
            info.normalized_lag > 1 && ~isnan(rise) && ...
            rise < 0.3 * max(info.lag_from_ref, eps);
        info.is_slow_rate = ~isnan(rise) && rise > 0.5 * tau;
    end

    info.is_delayed = info.is_delayed_strict;
end


function tc = first_crossing(t, s, thr)
    idx = find(s >= thr, 1, 'first');
    if isempty(idx)
        tc = NaN; return;
    elseif idx == 1
        tc = t(1); return;
    end
    s0 = s(idx-1); s1 = s(idx);
    t0 = t(idx-1); t1 = t(idx);
    if s1 == s0
        tc = t1;
    else
        tc = t0 + (thr - s0) * (t1 - t0) / (s1 - s0);
    end
end
