function out = run_condition(cfg)
% RUN_CONDITION  Run the pollen-tube ODE
% with parameter overrides, genotype switch, and an optional constant-velocity
% clamp for Stewman-style experiments.
%
% cfg fields (all optional except where noted):
%   .fig_type        'fig5' | 'fig6' | 'default'  (default 'fig6')
%   .genotype        'WT' | 'sth' | 'prk1' | 'prk5' | 'prk6' (default 'WT')
%   .param_overrides struct; fields replace entries in params (e.g. k_turn_1, k_turn_6,
%                    k_upg, S_signal_max). Special per-ovule keys:
%                      .sigma, .A_peak, .shape_factor — applied to every ovule.
%   .mat_times       1xN maturation-time vector. Figure S14 defaults:
%                    ovules 1-4 at t=2.0, 5-10 at t=0, sigma=100.
%                    For Figures 5, 6 and S12, start with main_figure_config.
%   .ovule_kw        cell array of extra name-value pairs passed to make_ovules
%                    (e.g. {'x_spacing', 120}).
%   .tspan           [t0 tf] (default [0 8])
%   .y0              7x1 initial state (default zeros)
%   .theta0_offset   scalar, added to y0(3) (default 0 radians)
%   .constant_v      scalar; if non-empty, clamps tip speed to this value
%                    for a constant-speed comparison.
%   .ode_fcn         function handle (default @final_bio_ode_v8_multisource_v5).
%                    Supply a compatible function handle to examine a modified model.
%   .solver          'ode15s' (default) | 'ode45' | 'ode15s_tight'
%                    main_figure_config uses ode15s_tight.
%
% Output struct:
%   .t, .y, .te, .ye, .ie - raw ODE output
%   .params_used          - final params struct actually passed to the solver
%   .ovules               - ovule struct array used
%   .cfg                  - echo of the input config

    %% ---- Defaults ----
    if ~isfield(cfg, 'fig_type'),        cfg.fig_type = 'fig6';        end
    if ~isfield(cfg, 'genotype'),        cfg.genotype = 'WT';          end
    if ~isfield(cfg, 'param_overrides'), cfg.param_overrides = struct();end
    if ~isfield(cfg, 'tspan'),           cfg.tspan = [0 8];            end
    if ~isfield(cfg, 'theta0_offset'),   cfg.theta0_offset = 0;        end
    if ~isfield(cfg, 'ovule_kw'),        cfg.ovule_kw = {};            end
    if ~isfield(cfg, 'solver'),          cfg.solver = 'ode15s';        end
    if ~isfield(cfg, 'ode_fcn'),         cfg.ode_fcn = @final_bio_ode_v8_multisource_v5; end

    [params_base, genotypes] = setup_parameters(cfg.fig_type);
    switch lower(cfg.genotype)
        case 'wt',  gp = genotypes(1).params;
        case 'sth', gp = genotypes(2).params;
        case 'prk1', gp = genotypes(3).params;
        case 'prk5', gp = genotypes(4).params;
        case 'prk6', gp = genotypes(5).params;
        otherwise,  error('run_condition:genotype', 'Unknown genotype "%s"', cfg.genotype);
    end

    %% ---- Ovule layout ----
    if ~isfield(cfg, 'mat_times')
        cfg.mat_times      = zeros(1, 10);
        cfg.mat_times(1:4) = 2.0;
    end
    ovules = make_ovules(cfg.mat_times, cfg.ovule_kw{:});

    %% ---- Apply overrides ----
    po = cfg.param_overrides;
    fns = fieldnames(po);
    for k = 1:numel(fns)
        fn = fns{k};
        val = po.(fn);
        switch fn
            case 'sigma'
                for j = 1:numel(ovules), ovules(j).sigma = val; end
            case 'A_peak'
                for j = 1:numel(ovules), ovules(j).A_peak = val; end
            case 'shape_factor'
                for j = 1:numel(ovules), ovules(j).shape_factor = val; end
            otherwise
                gp.(fn) = val;
        end
    end

    %% ---- Initial state ----
    if ~isfield(cfg, 'y0'), cfg.y0 = zeros(7, 1); end
    y0 = cfg.y0;
    y0(3) = y0(3) + cfg.theta0_offset;

    %% ---- Optional constant-velocity wrapper ----
    if isfield(cfg, 'constant_v') && ~isempty(cfg.constant_v)
        v_clamp  = cfg.constant_v;
        ode_wrap = @(t, y, p) constv_wrap(t, y, p, cfg.ode_fcn, v_clamp);
    else
        ode_wrap = cfg.ode_fcn;
    end

    %% ---- Assemble params struct the ODE expects ----
    gp.ovules        = ovules;
    % diffusion_tau is inherited above; preserve any requested override.
    gp.y_boundary    = params_base.y_boundary;
    gp.stigma_length = params_base.stigma_length;

    opts = odeset('Events', @stop_at_ovule_event);
    solver = str2func(cfg.solver);
    [t, y, te, ye, ie] = solver(ode_wrap, cfg.tspan, y0, opts, gp);

    out.t           = t;
    out.y           = y;
    out.te          = te;
    out.ye          = ye;
    out.ie          = ie;
    out.params_used = gp;
    out.ovules      = ovules;
    out.cfg         = cfg;
end


function dydt = constv_wrap(t, y, params, base_ode, v_clamp)
% Replace the tip-speed contribution with a constant clamp while leaving
% molecular dynamics and turning untouched.
    dydt = base_ode(t, y, params);
    theta = y(3);
    dydt(1) = v_clamp * cos(theta);
    dydt(2) = v_clamp * sin(theta);
    y_pos = y(2);
    if (y_pos <= 0 && dydt(2) < 0) || (y_pos >= params.y_boundary && dydt(2) > 0)
        dydt(2) = 0;
    end
end
