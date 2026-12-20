function dz = reduced_core_rhs(z, L, S, A, p)
% REDUCED_CORE_RHS  Spatially-frozen 3-variable signaling core of the pollen-tube
% model for root-count and local-stability calculations.
% State z = [C_LTH; C_STH; C_LURE1], where C_LURE1 is the SUM of both
% flank levels. Divide the third component by two for the mean level used
% in the manuscript. (L,S,A) are fixed inputs.
    C_LTH = max(0, z(1));  C_STH = max(0, z(2));  C_LURE1 = max(0, z(3));
    R24_free = max(0, p.R24_total - C_LTH - C_STH);
    P1_free  = max(0, p.P1_total  - C_STH - C_LURE1/2);   % /2 keeps the inner/outer convention
    sth_assembly = p.k_upg*S*p.P5_activity*C_LTH*P1_free;

    dC_LTH  = p.k_form_L*L*R24_free - p.k_diss_L*C_LTH ...
            - sth_assembly + p.k_down*C_STH;
    dC_STH  = sth_assembly - p.k_down*C_STH ...
              - p.P6_activity*p.k_hijack*A*C_STH;
    dC_LURE1 = p.P6_activity*(2*p.k_form_A*A*P1_free + 2*p.k_hijack*A*C_STH) ...
               - p.k_diss_A*C_LURE1; % factor 2: i+o

    dz = [dC_LTH; dC_STH; dC_LURE1];
end
