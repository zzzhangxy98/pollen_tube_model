function [value, isterminal, direction] = stop_at_ovule_event(t, y, params)
    x_pos = y(1);
    y_pos = y(2);
    min_dist_to_active_ovule = inf;
    for i = 1:length(params.ovules)
        ovule = params.ovules(i);
        if t >= ovule.t_mature
            dist = sqrt((x_pos - ovule.pos(1))^2 + (y_pos - ovule.pos(2))^2);
            if dist < min_dist_to_active_ovule
                min_dist_to_active_ovule = dist;
            end
        end
    end
    value = min_dist_to_active_ovule - params.arrival_distance;
    isterminal = 1;
    direction  = -1;
end
