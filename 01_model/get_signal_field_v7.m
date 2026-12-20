function [A_total, nearest_source] = get_signal_field_v7(x, y, t, params)
    if isscalar(x)
        A_total = 0;
    else
        A_total = zeros(size(x));
    end
    min_dist_sq = inf; nearest_source = [NaN, NaN];
    for i = 1:length(params.ovules)
        ovule = params.ovules(i);
        if t >= ovule.t_mature
            t_elapsed = t - ovule.t_mature;
            diffusion_factor = 1 - exp(-t_elapsed / params.diffusion_tau);
            dist_sq = (x - ovule.pos(1)).^2 + (y - ovule.pos(2)).^2;
            dist = sqrt(dist_sq);
            A_i = (ovule.A_peak * exp(-(dist / ovule.sigma).^ovule.shape_factor)) *  diffusion_factor;
            A_total = A_total + A_i;
            if isscalar(x) && dist_sq < min_dist_sq
                min_dist_sq = dist_sq;
                nearest_source = ovule.pos;
            end
        end
    end

    if ~isscalar(y)
        A_total(y > params.y_boundary) = 0;
    end
    if ~isscalar(x)
        nearest_source = [NaN, NaN];
    end
end
