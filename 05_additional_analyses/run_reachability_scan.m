function run_reachability_scan()
% RUN_REACHABILITY_SCAN  Capture outcomes across field range and amplitude.
%
% sigma is the effective spatial range of the ovular AtLURE1 field. A_peak is
% the normalized AtLURE1 source strength of each mature ovule. The default
% point is sigma = 100 um and A_peak = 10. The scan covers sigma = 82–200 um
% and A_peak = 5–20. RE stores all final positions. The map shows captures only.

root = setup_paths();
this_dir = fullfile(root, 'outputs', 'additional', 'reachability');

ax1n = 'sigma';  ax1 = logspace(log10(82), log10(200), 24);
ax2n = 'A_peak'; ax2 = logspace(log10(5), log10(20), 24);
def1 = 100; def2 = 10;
ov_x = 600:180:2220;
split_am = mean(ov_x([4 5]));
split_mp = mean(ov_x([6 7]));
post_edge = ov_x(end);
N1 = numel(ax1); N2 = numel(ax2);
RE = nan(N1, N2); CAP = false(N1, N2); OVI = nan(N1, N2);

fprintf('[fine %s x %s] %dx%d ...\n', ax1n, ax2n, N1, N2);
for i = 1:N1
    for j = 1:N2
        po = struct(ax1n, ax1(i), ax2n, ax2(j));
        r = run_condition(struct('fig_type', 'fig6', 'genotype', 'WT', ...
            'param_overrides', po, 'tspan', [0 8]));
        RE(i,j) = r.y(end,1);
        CAP(i,j) = ~isempty(r.te);
        if CAP(i,j)
            d = arrayfun(@(o) hypot(r.y(end,1)-o.pos(1), ...
                r.y(end,2)-o.pos(2)), r.ovules);
            [~, OVI(i,j)] = min(d);
        end
    end
    fprintf('  row %d/%d (sigma=%.0f): %.0f%% captured\n', ...
        i, N1, ax1(i), 100*sum(CAP(i,:))/N2);
end

save(fullfile(this_dir, 'scan_sigma_Apeak.mat'), ...
    'ax1', 'ax2', 'ax1n', 'ax2n', 'RE', 'CAP', 'OVI', ...
    'split_am', 'split_mp', 'post_edge', 'def1', 'def2');
fprintf('captured %.0f%%, overshoot %.0f%%, reach %.0f..%.0f, ovule %g..%g\n', ...
    100*sum(CAP(:))/numel(CAP), 100*sum(~CAP(:))/numel(CAP), ...
    min(RE(CAP)), max(RE(CAP)), min(OVI(CAP)), max(OVI(CAP)));

plot_reachability_scan();
end
