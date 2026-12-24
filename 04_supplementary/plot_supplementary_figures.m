function plot_supplementary_figures(scope)
% PLOT_SUPPLEMENTARY_FIGURES Redraw figures from locally computed results.
if nargin < 1, scope = 'all'; end
scope = validatestring(scope,{'all','s12','s14'});
root = setup_paths();
figdir = fullfile(root, 'outputs', 'supplementary', 'figures');
data = fullfile(root,'outputs','supplementary','data');
if ~strcmp(scope,'s12')
    plot_analysis_panels(scope);
    if strcmp(scope,'s14'), return; end
end
assert(isfile(fullfile(data,'local_results.mat')) && ...
    isfile(fullfile(data,'global_correlations.csv')) && ...
    isfile(fullfile(data,'global_effective_counts.csv')), ...
    'Run run_supplementary_analyses(''s12'') before redrawing Figure S12.');

% Figure S12. The local and global matrices use different color scales.
L = load(fullfile(data, 'local_results.mat'), 'S_local', 'sweep_params');
G = readtable(fullfile(data, 'global_correlations.csv'));
N = readtable(fullfile(data, 'global_effective_counts.csv'));
f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1100 800], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', 12);

M = L.S_local(:,1:5);
ax = axes(f, 'Position', [.112 .27 .303 .66]);
cols = {'Capture time', 'Position at y = 100 \mum', 'Peak turning rate', ...
    'Peak |\DeltaC_{LURE}|', 'Mean C_{STH}'};
% Use the same symmetric color scale for the combined and standalone panels.
draw_matrix(ax, M, param_labels(L.sweep_params), cols, 3.80964735182905);
ax.Position = [.112 .27 .303 .66];
cb = colorbar(ax);
cb.Position = [.425 .27 .015 .66];
cb.Label.String = 'Signed elasticity';
title(ax, 'Local sensitivity (24 parameters)', 'FontSize', 12);

ax = axes(f, 'Position', [.617 .27 .303 .66]);
cols = {'Final position', 'Capture', 'Capture position', 'Ovule index', 'Guidance onset'};
draw_matrix(ax, G{:,2:end}, param_labels(G.parameter), cols, 1);
ax.Position = [.617 .27 .303 .66];
cb = colorbar(ax);
cb.Position = [.93 .27 .015 .66];
cb.Label.String = 'Spearman \rho';
title(ax, 'Global sensitivity (22 parameters)', 'FontSize', 12);
xline(ax, 2.5, '-', 'Color', [.1 .1 .1], 'LineWidth', 1.5);

annotation(f, 'textbox', [.005 .945 .035 .04], 'String', 'A', 'FontName', 'Arial', ...
    'FontSize', 14, 'FontWeight', 'bold', 'LineStyle', 'none', 'Margin', 0);
annotation(f, 'textbox', [.51 .945 .035 .04], 'String', 'B', 'FontName', 'Arial', ...
    'FontSize', 14, 'FontWeight', 'bold', 'LineStyle', 'none', 'Margin', 0);
annotation(f, 'textbox', [.08 .025 .41 .04], ...
    'String', 'Individual parameter perturbations: \pm10%', 'Interpreter', 'tex', ...
    'FontSize', 11, 'LineStyle', 'none', 'HorizontalAlignment', 'center');
counts = {sprintf('Columns 1–2: all runs (n = %d)', N.N(1)), ...
          sprintf('Columns 3–5: captured runs (n = %d)', N.N(3))};
annotation(f, 'textbox', [.56 .025 .43 .065], 'String', counts, ...
    'FontSize', 11, 'LineStyle', 'none', 'HorizontalAlignment', 'center');

savefig(f, fullfile(figdir, 'FigureS12_parameter_sensitivity.fig'));
exportgraphics(f, fullfile(figdir, 'FigureS12_parameter_sensitivity.png'), 'Resolution', 300);
exportgraphics(f, fullfile(figdir, 'FigureS12_parameter_sensitivity.pdf'), 'ContentType', 'vector');
print(f, fullfile(figdir, 'FigureS12_parameter_sensitivity.svg'), '-dsvg');
close(f);
fprintf('Supplementary figures exported from saved data.\n');
end

function draw_matrix(ax, M, rows, cols, lim)
imagesc(ax, M, 'AlphaData', isfinite(M));
if all(isfinite(M),'all')
    ax.Color = [1 1 1];
else
    ax.Color = [.85 .85 .85];
end
colors = [.05 .36 .62; 1 1 1; .8 .35 .08];
colormap(ax, interp1([0 .5 1], colors, linspace(0,1,257)));
caxis(ax, [-lim lim]);
set(ax, 'FontName', 'Arial', 'FontSize', 11, ...
    'YTick', 1:size(M,1), 'YTickLabel', rows, 'XTick', 1:5, ...
    'XTickLabel', cols, 'TickLabelInterpreter', 'tex', 'TickLength', [0 0]);
xtickangle(ax, 48);
for i = 1:size(M,1)
    for j = 1:size(M,2)
        v = M(i,j);
        ink = [.12 .12 .12];
        if abs(v) > .58*lim, ink = [1 1 1]; end
        if isnan(v)
            s = 'NA';
        elseif abs(v) < .005
            s = '0.00';
        else
            s = sprintf('%.2f', v);
        end
        text(ax, j, i, s, 'HorizontalAlignment', 'center', ...
            'FontName', 'Arial', 'FontSize', 10.5, 'Color', ink);
    end
end
end

function result = param_labels(names)
result = cell(size(names));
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
    result{i} = n;
end
end
