function run_reachability_scan()
% RUN_REACHABILITY_SCAN  Capture outcomes across field range and amplitude.
%
% sigma is the effective spatial range of the ovular AtLURE1 field. A_peak is
% the normalized AtLURE1 source strength of each mature ovule. The default
% point is sigma = 99 um and A_peak = 10. The scan covers sigma = 82–200 um
% and A_peak = 5–20. RE stores all final positions. The map shows captures only.

root = setup_paths();
this_dir = fullfile(root, 'outputs', 'additional', 'reachability');

ax1n = 'sigma';  ax1 = logspace(log10(82), log10(200), 24);
ax2n = 'A_peak'; ax2 = logspace(log10(5), log10(20), 24);
cfg = main_figure_config('fig6');
ref = make_ovules(cfg.mat_times,'sigma',cfg.param_overrides.sigma);
def1 = ref(1).sigma; def2 = ref(1).A_peak;
ov_x = 600:180:2220;
split_am = mean(ov_x([4 5]));
split_mp = mean(ov_x([6 7]));
post_edge = ov_x(end);
N1 = numel(ax1); N2 = numel(ax2);
RE = nan(N1, N2); CAP = false(N1, N2); OVI = nan(N1, N2);

fprintf('[fine %s x %s] %dx%d ...\n', ax1n, ax2n, N1, N2);
workers = 0;
if license('test','Distrib_Computing_Toolbox') && ~isempty(ver('parallel'))
    pool = gcp('nocreate');
    if ~isempty(pool), workers = pool.NumWorkers; end
end
parfor (i = 1:N1, workers)
    for j = 1:N2
        po = struct(ax1n, ax1(i), ax2n, ax2(j));
        trial = cfg;
        trial.param_overrides = po;
        r = run_condition(trial);
        assert(~isempty(r.te) || abs(r.t(end)-8)<1e-10, 'Integration stopped early.');
        RE(i,j) = r.y(end,1);
        CAP(i,j) = ~isempty(r.te);
        if ~isempty(r.te)
            d = arrayfun(@(o) hypot(r.y(end,1)-o.pos(1), ...
                r.y(end,2)-o.pos(2)), r.ovules);
            [~, id] = min(d);
            OVI(i,j) = id;
        end
    end
end

save(fullfile(this_dir, 'scan_sigma_Apeak.mat'), ...
    'ax1', 'ax2', 'ax1n', 'ax2n', 'RE', 'CAP', 'OVI', ...
    'split_am', 'split_mp', 'post_edge', 'def1', 'def2');
fprintf('captured %.0f%%, overshoot %.0f%%, reach %.0f..%.0f, ovule %g..%g\n', ...
    100*sum(CAP(:))/numel(CAP), 100*sum(~CAP(:))/numel(CAP), ...
    min(RE(CAP)), max(RE(CAP)), min(OVI(CAP)), max(OVI(CAP)));

plot_reachability_scan();
end
