function [cfg,delays,HAE,idx] = main_figure_config(fig_type)
% MAIN_FIGURE_CONFIG Shared WT settings and apical activation times (hours).
% The three representative conditions are a subset of the nine scenarios.
% At pollination, each source has amplitude A_peak*(1-exp(t_mature/tau)).
% Convert baseline amplitudes to onset times once. Sensitivity runs hold
% these times fixed when varying the peak amplitude or time constant.
apical = interp1([1 6 9],[8.5 4.0 1.5],1:9);
delays = 13*log1p(-apical/10);
HAE = [24; 36; 42];
idx = [9; 6; 1];
cfg.fig_type = validatestring(fig_type,{'fig5','fig6'});
cfg.genotype = 'WT';
cfg.solver = 'ode15s_tight';
cfg.param_overrides = struct('sigma',99);
cfg.mat_times = repmat(13*log1p(-8.6/10),1,10);
cfg.mat_times(1:4) = delays(idx(HAE==24));
end
