function plot_reachability_scan()
% PLOT_REACHABILITY_SCAN Plot the latest reachability scan.

root = setup_paths();
this_dir = fullfile(root, 'outputs', 'additional', 'reachability');
scan_file = fullfile(this_dir, 'scan_sigma_Apeak.mat');
assert(isfile(scan_file),'Run run_reachability_scan before redrawing the map.');
R = load(scan_file, ...
    'ax1', 'ax2', 'RE', 'CAP', 'split_am', 'split_mp', ...
    'post_edge', 'def1', 'def2');

RR = R.RE';
RR(~R.CAP') = NaN;
% The samples are evenly spaced in log coordinates. Use those coordinates
% for the image, contours and marker, and label ticks in physical units.
x = log10(R.ax1);
y = log10(R.ax2);
x_ticks = [82 100 120 150 180 200];
y_ticks = [5 6 8 10 12 15 20];
fig = figure('Position', [80 80 820 600], 'Color', 'w', 'Visible', 'off');
ax = axes('Parent', fig, 'Color', [0.82 0.82 0.82]);
hold(ax, 'on');
imagesc(ax, x([1 end]), y([1 end]), RR, 'AlphaData', ~isnan(RR));
axis(ax, 'xy');
set(ax, 'XTick', log10(x_ticks), 'XTickLabel', string(x_ticks), ...
    'YTick', log10(y_ticks), 'YTickLabel', string(y_ticks), 'FontSize', 11);
xlim(ax, x([1 end]));
ylim(ax, y([1 end]));
colormap(ax, parula);
cb = colorbar(ax);
cb.Label.String = 'captured reach (\mum)';
caxis(ax, [min(R.RE(R.CAP)) R.post_edge]);
[c, h] = contour(ax, x, y, RR, [R.split_am R.split_mp R.post_edge], ...
    'k-', 'LineWidth', 1.5);
clabel(c, h, 'FontSize', 9, 'LabelSpacing', 350);
plot(ax, log10(R.def1), log10(R.def2), 'p', 'MarkerSize', 18, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
text(ax, log10(R.def1/1.03), log10(R.def2), 'Baseline', 'Color', 'k', ...
    'HorizontalAlignment', 'right', 'FontWeight', 'bold', 'FontSize', 10);
xlabel(ax, '\sigma  (effective AtLURE1 range, \mum)', 'FontSize', 12);
ylabel(ax, 'A_{peak}  (relative AtLURE1 source strength)', 'FontSize', 12);

saveas(fig, fullfile(this_dir, 'fig_reach_sigma_Apeak.png'));
savefig(fig, fullfile(this_dir, 'fig_reach_sigma_Apeak.fig'));
close(fig);
fprintf('saved fig_reach_sigma_Apeak.png\n');
end
