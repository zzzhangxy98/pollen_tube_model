function plot_analysis_panels(scope)
% PLOT_ANALYSIS_PANELS Draw Figure S14 and the additional analyses.
if nargin < 1, scope = 'all'; end
scope = validatestring(scope,{'all','s14'});
root = setup_paths();
out = fullfile(root, 'outputs', 'supplementary');
data = fullfile(out,'data');
figdir = fullfile(out, 'figures');
assert(isfile(fullfile(data,'position_ensemble.mat')), ...
    'Run run_supplementary_analyses before redrawing the panels.');
scan = fullfile(root,'outputs','additional','reachability','scan_sigma_Apeak.mat');
if strcmp(scope,'all')
    assert(isfile(fullfile(data,'steady_states.csv')) && isfile(scan) && ...
        isfile(fullfile(data,'global_effective_counts.csv')), ...
        'Run run_supplementary_analyses to compute all panels first.');
end

% Figure S14. Matched starting positions, with zero initial heading.
D = load(fullfile(data, 'position_ensemble.mat'), 'ensemble');
tt = linspace(0, 6, 300)';
dt = 0.02;
C = nan(300, 20, 2);
V = C;
for g = 1:2
    for i = 1:20
        r = D.ensemble{i,g};
        [t, ~, cc] = extract_clure_series(r);
        % Differentiate each resampled x trajectory before averaging.
        [~, tv, xf] = extract_velocity(r, 'resample_dt', dt);
        C(:,i,g) = interp1(t, cc, tt);
        V(:,i,g) = interp1(tv, gradient(xf,dt), tt);
    end
end
% The final velocity sample may precede the final state of a trajectory.
count = @(a) squeeze(sum(isfinite(a), 2));
cut = find(all([count(C) count(V)] >= 15, 2), 1, 'last');
tt = tt(1:cut);
C = C(1:cut,:,:);
V = V(1:cut,:,:);
avail = count(C);
avail_vx = count(V);
avg = @(a) squeeze(mean(a, 2, 'omitnan'));
spread = @(a) squeeze(std(a, 0, 2, 'omitnan'));
means = {avg(C), avg(V)};
deviations = {spread(C), spread(V)};
curves = array2table([tt means{1} deviations{1} avail means{2} deviations{2} avail_vx], ...
    'VariableNames',{'time_h','C_WT','C_sth4','C_SD_WT','C_SD_sth4','C_N_WT','C_N_sth4', ...
    'vx_WT','vx_sth4','vx_SD_WT','vx_SD_sth4','vx_N_WT','vx_N_sth4'});
writetable(curves, fullfile(out, 'data', 'FigureS14_curves.csv'));
save(fullfile(out, 'data', 'FigureS14_plotted_data.mat'), ...
    'tt', 'C', 'V', 'avail', 'avail_vx', 'cut');

f = panel_figure(1000, 420);
tiledlayout(f, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
colors = [.05 .36 .62; .8 .35 .08];
styles = {'-', '--'};
names = {'WT', '{\it sth4}'};
units = {'C_{LURE}^{avg} (a.u.)', ['Longitudinal velocity (' char(181) 'm h^{-1})']};
for k = 1:2
    ax = nexttile;
    hold(ax, 'on');
    title(ax, ' ');
    for g = 1:2
        m = means{k}(:,g);
        sd = deviations{k}(:,g);
        valid = isfinite(m) & isfinite(sd);
        patch(ax, [tt(valid); flipud(tt(valid))], ...
            [m(valid)-sd(valid); flipud(m(valid)+sd(valid))], colors(g,:), ...
            'FaceAlpha', .13, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, tt, m, styles{g}, 'Color', colors(g,:), ...
            'LineWidth', 2, 'DisplayName', names{g});
    end
    xlabel(ax, 'Time (h)');
    ylabel(ax, units{k});
    legend(ax, 'Location', 'northwest');
    box(ax, 'on');
    xlim(ax, [0 ceil(tt(end))]);
    xticks(ax, 0:ceil(tt(end)));
    if k == 2, ylim(ax, [0 820]); end
    panel_letter(f, char('A'+k-1), .006+(k-1)*.472, .985);
end
drawnow;
export_publication_figure(f, fullfile(figdir, 'FigureS14_guidance_and_speed'));

if strcmp(scope,'s14'), return; end

% Steady-state complex levels and eigenvalues on the fixed-input grid.
T = readtable(fullfile(data, 'steady_states.csv'));
ss = unique(T.S);
aa = unique(T.A);
f = panel_figure(950, 750);
tiledlayout(f, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
vars = {'C_LTH', 'C_STH', 'C_LURE_avg', 'max_real_eig'};
titles = {'C_{LTH}', 'C_{STH}', 'C_{LURE}^{avg}', 'Maximum Re(\lambda)'};
for k = 1:4
    M = nan(numel(ss), numel(aa));
    for i = 1:height(T)
        M(ss == T.S(i), aa == T.A(i)) = T.(vars{k})(i);
    end
    ax = nexttile;
    imagesc(ax, aa, ss, M);
    axis(ax, 'xy');
    title(ax, titles{k});
    xlabel(ax, 'A');
    ylabel(ax, 'S');
    colormap(ax, blue_map);
    cb = colorbar(ax);
    if k <= 3
        caxis(ax, [0 1]);
        cb.Label.String = 'Normalized complex level';
    else
        cb.Label.String = 'h^{-1}';
    end
end
panel_letter(f, 'A', .006, .985);
panel_letter(f, 'B', .506, .985);
panel_letter(f, 'C', .006, .485);
panel_letter(f, 'D', .506, .485);
export_panel(f, 'Steady_states_and_stability', figdir);

% Complete parameter coverage, with one signed color scale per matrix.
L = load(fullfile(data, 'local_results.mat'), 'S_local', 'sweep_params');
M = L.S_local(:,1:5);
f = panel_figure(850, 900);
cols = {'Capture time', 'Position at y = 100 \mum', 'Peak turning rate', ...
    'Peak |\DeltaC_{LURE}|', 'Mean C_{STH}'};
matrix_plot(M, labels(L.sweep_params), cols, max(abs(M), [], 'all'), 'Signed elasticity');
title('Local sensitivity  |  24 parameters, \pm10%', 'FontSize', 15);
xtickangle(28);
export_panel(f, 'Sensitivity_local', figdir);

G = readtable(fullfile(data, 'global_correlations.csv'));
N = readtable(fullfile(data, 'global_effective_counts.csv'));
f = panel_figure(900, 870);
cols = {'Final position', 'Capture', 'Capture position', 'Ovule index', 'Guidance onset'};
matrix_plot(G{:,2:end}, labels(G.parameter), cols, 1, 'Spearman \rho');
title(sprintf('Global sensitivity  |  %d parameters, %d samples', height(G), N.N(1)), ...
    'FontSize', 15);
xtickangle(20);
xlabel(sprintf('First 2 columns: all runs (n = %d); last 3: captured runs (n = %d)', ...
    N.N(1), N.N(3)), 'FontSize', 11);
xline(2.5, '-', 'Color', [.1 .1 .1], 'LineWidth', 1.8);
export_panel(f, 'Sensitivity_global', figdir);

% Image pixels are equally spaced in log coordinates for this sampling grid.
R = load(scan);
M = R.RE';
M(~R.CAP') = NaN;
x_ticks = [82 100 120 150 180 200];
y_ticks = [5 6 8 10 12 15 20];
f = panel_figure(800, 580);
ax = axes(f);
imagesc(ax, log10(R.ax1([1 end])), log10(R.ax2([1 end])), M, 'AlphaData', isfinite(M));
set(ax, 'Color', [.85 .85 .85], ...
    'XTick', log10(x_ticks), 'XTickLabel', string(x_ticks), ...
    'YTick', log10(y_ticks), 'YTickLabel', string(y_ticks));
axis(ax, 'xy');
hold(ax, 'on');
plot(ax, log10(R.def1), log10(R.def2), 'p', 'MarkerSize', 15, ...
    'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
xlabel(ax, '\sigma (\mum)');
ylabel(ax, 'A_{peak} (a.u.)');
title(ax, 'Captured position across field range and amplitude', 'FontSize', 15);
colormap(ax, blue_map);
cb = colorbar(ax);
cb.Label.String = 'Longitudinal capture position (\mum)';
export_panel(f, 'Reachability_summary', figdir);
fprintf('All five figures exported\n');
end

function f = panel_figure(width, height)
f = figure('Visible', 'off', 'Position', [80 80 width height], 'Color', 'w', ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', 12);
end

function panel_letter(f, label, x, y)
annotation(f, 'textbox', [x y-.05 .035 .05], 'String', label, ...
    'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'bold', ...
    'LineStyle', 'none', 'Margin', 0, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end

function export_panel(f, name, out)
savefig(f, fullfile(out, [name '.fig']));
exportgraphics(f, fullfile(out, [name '.png']), 'Resolution', 300);
exportgraphics(f, fullfile(out, [name '.pdf']), 'ContentType', 'vector');
close(f);
end

function matrix_plot(M, rows, cols, lim, cbtext)
imagesc(M, 'AlphaData', isfinite(M));
ax = gca;
ax.Color = [.85 .85 .85];
colors = [.05 .36 .62; 1 1 1; .8 .35 .08];
colormap(ax, interp1([0 .5 1], colors, linspace(0,1,257)));
caxis(ax, [-lim lim]);
set(ax, 'YTick', 1:size(M,1), 'YTickLabel', rows, 'XTick', 1:size(M,2), ...
    'XTickLabel', cols, 'TickLabelInterpreter', 'tex', 'FontSize', 12, 'TickLength', [0 0]);
cb = colorbar(ax);
cb.Label.String = cbtext;
for i = 1:size(M,1)
    for j = 1:size(M,2)
        value = M(i,j);
        ink = [.12 .12 .12];
        if abs(value) > .58*lim, ink = [1 1 1]; end
        if isnan(value)
            s = 'NA';
        elseif abs(value) < .005
            s = '0.00';
        else
            s = sprintf('%.2f', value);
        end
        text(ax, j, i, s, 'HorizontalAlignment', 'center', 'FontSize', 11, 'Color', ink);
    end
end
end

function cmap = blue_map
cmap = interp1([0 1], [.95 .98 1; .05 .36 .62], linspace(0,1,256));
end

function out = labels(names)
out = cell(size(names));
for i = 1:numel(names)
    n = names{i};
    switch n
        case 'diffusion_tau', n = '\tau_{field}';
        case 'sigma', n = '\sigma';
        case 'W', n = 'w';
        case 'n_v', n = 'n';
        case 'R24_total', n = 'R24_{total}';
        case 'P1_total', n = 'P1_{total}';
        otherwise
            idx = find(n == '_', 1);
            if ~isempty(idx)
                n = [n(1:idx-1) '_{' strrep(n(idx+1:end), '_', ',') '}'];
            end
            n = strrep(n, 'lth', 'LTH');
            n = strrep(n, 'sth', 'STH');
    end
    out{i} = n;
end
end
