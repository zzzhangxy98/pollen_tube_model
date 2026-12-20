function [cfg,delays,HAE,idx] = main_figure_config(fig_type)
% MAIN_FIGURE_CONFIG Shared settings for Figures 5, 6 and S12 and Movie S2.
% The WT configuration starts at the 36 HAE setting used in both figures.
delays = 0:0.3:2.4;
HAE = [24;36;42];
apical = [2.4;1.8;0.9];
idx = arrayfun(@(d)find(abs(delays-d)<1e-12,1),apical);

cfg.fig_type = validatestring(fig_type,{'fig5','fig6'});
cfg.genotype = 'WT';
cfg.solver = 'ode15s_tight';
cfg.param_overrides = struct('sigma',95);
cfg.mat_times = zeros(1,10);
cfg.mat_times(1:4) = delays(idx(HAE==36));
end
