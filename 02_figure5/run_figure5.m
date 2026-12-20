function out = run_figure5(root_dir)
% RUN_FIGURE5 Reproduce Figure 5B and 5E-G across nine maturation settings.
if nargin<1, root_dir=setup_paths(); end

[cfg,delays,HAE,idx] = main_figure_config('fig5');
n = numel(delays);
runs = cell(n,1);
factor = nan(n,1); target = nan(n,1); arrived = false(n,1);
final_time = nan(n,1); final_x_um = nan(n,1); final_y_um = nan(n,1);
peak_abs_delta_CLURE = nan(n,1);

fprintf('\n[Figure 5] Running %d equally spaced delays...\n',n);
for i=1:n
    cfg.mat_times(1:4)=delays(i);
    runs{i}=run_condition(cfg);
    r=runs{i};
    exit_idx=find(r.y(:,1)>=r.params_used.stigma_length,1);
    assert(~isempty(exit_idx),'Tube did not exit the stigma in scenario %d.',i);
    t_exit=r.t(exit_idx);
    numerator=1-exp(-(t_exit-delays(i))/r.params_used.diffusion_tau);
    denominator=1-exp(-t_exit/r.params_used.diffusion_tau);
    factor(i)=numerator/denominator;
    arrived(i)=~isempty(r.te);
    target(i)=target_index(r);
    final_time(i)=r.t(end); final_x_um(i)=r.y(end,1); final_y_um(i)=r.y(end,2);
    peak_abs_delta_CLURE(i)=max(abs(r.y(:,6)-r.y(:,7)));
    fprintf('  delay %.1f h -> fraction %.3f, ovule %g\n', ...
        delays(i),factor(i),target(i));
end

expected_fraction=[1.00 0.93 0.85 0.77 0.67 0.56 0.43 0.29 0.13]';
assert(all(arrived),'All nine Figure 5 scenarios must be captured.');
assert(all(isfinite(factor) & factor>=0),'All maturity fractions must be finite and non-negative.');
assert(all(diff(factor)<0),'Maturity fractions must decrease with increasing delay.');
assert(max(abs(factor-expected_fraction))<0.035, ...
    'Equal-delay fractions no longer reproduce the intended 1.00...0.13 sequence.');

scenario=(1:n)'; t_phase2=delays';
summary=table(scenario,t_phase2,factor,arrived,target,final_time, ...
    final_x_um,final_y_um,peak_abs_delta_CLURE);
writetable(summary,fullfile(root_dir,'outputs','tables','Figure5_equal_spacing_summary.csv'));
save(fullfile(root_dir,'outputs','data','Figure5_equal_spacing_results.mat'), ...
    'runs','delays','factor','target','summary','-v7.3');
for i=1:n
    result=runs{i}; t_phase2=delays(i); factor_val=factor(i); scenario_index=i; %#ok<NASGU>
    save(fullfile(root_dir,'outputs','data',sprintf('Figure5_scenario_%02d.mat',i)), ...
        'result','t_phase2','factor_val','scenario_index');
end

% Explicit mapping used by the manuscript trajectory panel.
t_phase2=reshape(delays(idx),[],1);
ovule_index=target(idx);
mapping=table(HAE,t_phase2,factor(idx),ovule_index, ...
    'VariableNames',{'HAE_hours','t_phase2_hours','maturity_fraction','ovule_index'});
writetable(mapping,fullfile(root_dir,'outputs','tables','Figure5_HAE_mapping.csv'));

plot_panel_B(root_dir,runs{idx(HAE==24)});
plot_panel_E(root_dir,runs,delays,idx,HAE);
plot_panel_FG(root_dir,runs,factor);

out=struct('runs',{runs},'delays',delays,'factor',factor,'target',target,'summary',summary);
fprintf('[Figure 5] PASS: equal-delay maturity fractions %s\n', ...
    strtrim(sprintf('%.2f ',factor)));
end

function plot_panel_B(root_dir,r)
fig=figure('Color','w','Position',[80 80 760 560],'Visible','off');
plot(r.t,r.y(:,4),'-','LineWidth',2.4,'Color',[0.30 0.75 0.93], ...
    'DisplayName','C_{LTH}'); hold on;
plot(r.t,r.y(:,5),'-','LineWidth',2.4,'Color',[0.00 0.45 0.74], ...
    'DisplayName','C_{STH}');
plot(r.t,mean(r.y(:,6:7),2),'-','LineWidth',2.4,'Color',[0.85 0.33 0.10], ...
    'DisplayName','C_{LURE}^{avg}');
xlabel('Time (h)'); ylabel('Normalized concentration');
grid on; box on; xlim([0 4.8]); ylim([0 1.05]);
lgd=legend('Location','west','Units','normalized');
lgd.Position(1)=0.26;
export_publication_figure(fig,fullfile(root_dir,'outputs','figures','Figure5B_complex_dynamics'));
end

function plot_panel_E(root_dir,runs,delays,idx,HAE)
fig=figure('Color','w','Position',[60 60 1200 720],'Visible','off');
tl=tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
for k=1:3
    r=runs{idx(k)}; ax=nexttile(tl); hold(ax,'on');
    [X,Y]=meshgrid(linspace(0,2300,280),linspace(0,240,90));
    [A,~]=get_signal_field_v7(X,Y,r.t(end),r.params_used);
    contourf(ax,X/1000,Y/1000,A,35,'LineStyle','none');
    colormap(ax,parula); caxis(ax,[0 10]);
    ox=arrayfun(@(o)o.pos(1),r.ovules)/1000;
    oy=arrayfun(@(o)o.pos(2),r.ovules)/1000;
    plot(ax,ox,oy,'m*','MarkerSize',9,'LineWidth',1.3);
    plot(ax,r.y(:,1)/1000,r.y(:,2)/1000,'-','Color',[1.00 0.75 0.15],'LineWidth',3);
    plot(ax,r.y(end,1)/1000,r.y(end,2)/1000,'o','MarkerFaceColor',[1.00 0.75 0.15], ...
        'MarkerEdgeColor','w','MarkerSize',7);
    yline(ax,0.2,'k--','LineWidth',1.2);
    text(ax,0.03,0.78,sprintf('%d HAE; delay %.1f h',HAE(k),delays(idx(k))), ...
        'Units','normalized','FontWeight','bold','Color','w','FontSize',10);
    xlim(ax,[0 2.3]); ylim(ax,[0 0.24]); box(ax,'on');
    ylabel(ax,'y (mm)');
    if k<3, ax.XTickLabel=[]; else, xlabel(ax,'x (mm)'); end
end
export_publication_figure(fig,fullfile(root_dir,'outputs','figures','Figure5E_equal_delay_trajectories'));
end

function plot_panel_FG(root_dir,runs,factor)
n=numel(runs); colors=jet(n); labels=cell(n,1);
for i=1:n, labels{i}=sprintf('Fraction %.2f',factor(i)); end

% Figure 5F: guidance-complex abundance.
figF=figure('Color','w','Position',[80 80 980 600],'Visible','off'); hold on;
for i=1:n
    plot(runs{i}.t,mean(runs{i}.y(:,6:7),2),'-','Color',colors(i,:), ...
        'LineWidth',2.2,'DisplayName',labels{i});
end
xlabel('Time (h)'); ylabel('C_{LURE}^{avg}');
legend('Location','eastoutside'); grid on; box on; xlim([0 4.6]); ylim([0 1.02]);
export_publication_figure(figF,fullfile(root_dir,'outputs','figures','Figure5F_CLURE_abundance'));

% Figure 5G: guidance-complex lateral asymmetry.
figG=figure('Color','w','Position',[80 80 980 600],'Visible','off'); hold on;
for i=1:n
    r=runs{i}; stop=find(r.y(:,2)>=180,1); if isempty(stop), stop=numel(r.t); end
    plot(r.t(1:stop),r.y(1:stop,6)-r.y(1:stop,7),'-','Color',colors(i,:), ...
        'LineWidth',2.2,'DisplayName',labels{i});
end
xlabel('Time (h)'); ylabel('\DeltaC_{LURE} (inner - outer)');
legend('Location','eastoutside'); grid on; box on; xlim([0 4.6]); ylim([0 0.08]);
export_publication_figure(figG,fullfile(root_dir,'outputs','figures','Figure5G_CLURE_asymmetry'));
end

function idx=target_index(r)
if isempty(r.te), idx=NaN; return; end
d=arrayfun(@(o)hypot(r.y(end,1)-o.pos(1),r.y(end,2)-o.pos(2)),r.ovules);
[~,idx]=min(d);
end
