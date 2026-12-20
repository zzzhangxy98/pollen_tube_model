function ovules = make_ovules(maturation_times, varargin)
% MAKE_OVULES  Construct ovule positions, maturation times, and field parameters.
%
% Inputs:
%   maturation_times - 1xN vector of t_mature values (hours)
%   Optional name-value pairs (all applied uniformly to every ovule):
%     'A_peak'       (default 10.0)
%     'sigma'        (default 100)
%     'shape_factor' (default 2)
%     'x_start'      (default 600 µm)
%     'x_spacing'    (default 180 µm)
%     'y_ovule_line' (default 200 µm == y_boundary)
%
% Output:
%   ovules - 1xN struct array with fields pos, t_mature, A_peak, sigma, shape_factor

    p = inputParser;
    addParameter(p, 'A_peak',       10.0, @isscalar);
    addParameter(p, 'sigma',        100,  @isscalar);
    addParameter(p, 'shape_factor', 2,    @isscalar);
    addParameter(p, 'x_start',      600,  @isscalar);
    addParameter(p, 'x_spacing',    180,  @isscalar);
    addParameter(p, 'y_ovule_line', 200,  @isscalar);
    parse(p, varargin{:});
    args = p.Results;

    n = numel(maturation_times);
    x_positions = args.x_start : args.x_spacing : ...
                  (args.x_start + (n - 1) * args.x_spacing);

    ovules = struct('pos', {}, 't_mature', {}, 'A_peak', {}, ...
                    'sigma', {}, 'shape_factor', {});
    for i = 1:n
        ovules(i).pos          = [x_positions(i), args.y_ovule_line];
        ovules(i).t_mature     = maturation_times(i);
        ovules(i).A_peak       = args.A_peak;
        ovules(i).sigma        = args.sigma;
        ovules(i).shape_factor = args.shape_factor;
    end
end
