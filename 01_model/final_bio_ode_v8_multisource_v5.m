function dydt = final_bio_ode_v8_multisource_v5(t, y, params)
    x=y(1); y_pos=y(2); theta=y(3); C_LTH=y(4); C_STH=y(5); C_LURE1_i=y(6); C_LURE1_o=y(7);
    [S_signal_max, P5_activity, P6_activity, L_signal, R24_total, P1_total, k_form_L, k_diss_L, k_upg, k_down, k_form_A, k_diss_A, k_hijack, k_diff, v_min, v_add_LTH, v_add_STH, J_lth, J_sth, n_v, k_decay, k_turn_1, k_turn_6, W, stigma_length, y_boundary] = ...
    deal(params.S_signal_max, params.P5_activity, params.P6_activity, params.L_signal, params.R24_total, params.P1_total, params.k_form_L, params.k_diss_L, params.k_upg, params.k_down, params.k_form_A, params.k_diss_A, params.k_hijack, params.k_diff, params.v_min, ...
    params.v_add_LTH, params.v_add_STH, params.J_lth, params.J_sth, params.n_v, params.k_decay, params.k_turn_1, params.k_turn_6, params.W, params.stigma_length, params.y_boundary);
    C_LTH=max(0,C_LTH); C_STH=max(0,C_STH); C_LURE1_i=max(0,C_LURE1_i); C_LURE1_o=max(0,C_LURE1_o);

    if x <= stigma_length
        S_signal = 0; A_avg_field = 0;
    else
        S_signal = S_signal_max; [A_avg_field, ~] = get_signal_field_v7(x, y_pos, t, params);
    end

    xi=x-0.5*W*sin(theta);yi=y_pos+0.5*W*cos(theta);
    xo=x+0.5*W*sin(theta);yo=y_pos-0.5*W*cos(theta);

    [A_i, ~] = get_signal_field_v7(xi, yi, t, params);
    [A_o, ~] = get_signal_field_v7(xo, yo, t, params);
    C_LURE1_avg=(C_LURE1_i+C_LURE1_o)/2;
    R24_free=max(0,R24_total-C_LTH-C_STH);
    P1_free=max(0,P1_total-C_STH-C_LURE1_avg);
    sth_assembly=k_upg*S_signal*P5_activity*C_LTH*P1_free;

    dCLTH_dt=k_form_L*L_signal*R24_free-k_diss_L*C_LTH-sth_assembly+k_down*C_STH;
    dCSTH_dt=sth_assembly-k_down*C_STH-P6_activity*k_hijack*A_avg_field*C_STH;
    dCLURE1i_dt=P6_activity*(k_form_A*A_i*P1_free+k_hijack*A_i*C_STH)-k_diss_A*C_LURE1_i-k_diff*(C_LURE1_i-C_LURE1_o);
    dCLURE1o_dt=P6_activity*(k_form_A*A_o*P1_free+k_hijack*A_o*C_STH)-k_diss_A*C_LURE1_o-k_diff*(C_LURE1_o-C_LURE1_i);
    v_ideal=v_min+v_add_LTH*(C_LTH^n_v/(J_lth^n_v+C_LTH^n_v))+v_add_STH*(C_STH^n_v/(J_sth^n_v+C_STH^n_v));
    v_mag=max(0,v_ideal*exp(-k_decay*t));
    delta_C_LURE1=C_LURE1_i-C_LURE1_o;
    delta_A=A_i-A_o;
    dtheta_dt=k_turn_1*delta_C_LURE1+k_turn_6*P6_activity*delta_A;
    dxdt=v_mag*cos(theta); dydt_pos=v_mag*sin(theta);
    if (y_pos<=0 && dydt_pos < 0) || (y_pos >= y_boundary && dydt_pos > 0)
        dydt_pos = 0;
    end
    dydt = [dxdt; dydt_pos; dtheta_dt; dCLTH_dt; dCSTH_dt; dCLURE1i_dt; dCLURE1o_dt];
end
