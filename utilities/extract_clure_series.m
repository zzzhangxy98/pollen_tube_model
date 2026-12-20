function [t, C_LURE1_sum, C_LURE1_avg, C_LURE1_diff, C_STH, C_LTH] = extract_clure_series(result)
% EXTRACT_CLURE_SERIES  Pull molecular time series from an ODE result.
%
% Returns:
%   t           (Nx1)  time vector
%   C_LURE1_sum  (Nx1)  C_LURE1_i + C_LURE1_o  (sum of the flank levels; twice the pool-average level)
%   C_LURE1_avg  (Nx1)  (C_LURE1_i + C_LURE1_o)/2
%   C_LURE1_diff (Nx1)  C_LURE1_i - C_LURE1_o  (one component of turning)
%   C_STH       (Nx1)
%   C_LTH       (Nx1)

    t           = result.t;
    C_LTH       = result.y(:, 4);
    C_STH       = result.y(:, 5);
    C_LURE1_i    = result.y(:, 6);
    C_LURE1_o    = result.y(:, 7);
    C_LURE1_sum  = C_LURE1_i + C_LURE1_o;
    C_LURE1_avg  = C_LURE1_sum / 2;
    C_LURE1_diff = C_LURE1_i - C_LURE1_o;
end
