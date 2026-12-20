function [wt,sth] = run_figure6(root_dir)
% RUN_FIGURE6 Reproduce Figure 6B and the model animation, Movie S2.
if nargin<1, root_dir=setup_paths(); end

fprintf('\n[Figure 6] Running WT and sth at 36 HAE...\n');
cfg=main_figure_config('fig6');
wt=run_condition(cfg);
cfg.genotype='sth';
sth=run_condition(cfg);
wt_target=target_index(wt); sth_target=target_index(sth);
assert(~isempty(wt.te) && wt_target==5,'WT must capture ovule 5.');
assert(~isempty(sth.te) && sth_target==2,'sth must capture ovule 2.');

genotype={'WT';'sth'}; arrived=[~isempty(wt.te);~isempty(sth.te)];
target=[wt_target;sth_target]; final_time=[wt.t(end);sth.t(end)];
final_x_um=[wt.y(end,1);sth.y(end,1)]; final_y_um=[wt.y(end,2);sth.y(end,2)];
HAE_hours=[36;36];
t_phase2_hours=[wt.ovules(1).t_mature;sth.ovules(1).t_mature];
summary=table(genotype,arrived,target,final_time,final_x_um,final_y_um,HAE_hours,t_phase2_hours);
writetable(summary,fullfile(root_dir,'outputs','tables','Figure6_WT_sth_summary.csv'));
save(fullfile(root_dir,'outputs','data','Figure6_WT_sth_results.mat'),'wt','sth','summary');

plot_panel_B(root_dir,wt,sth);
generate_movie(root_dir,wt,sth);
fprintf('[Figure 6] PASS: WT -> ovule %d; sth -> ovule %d\n',wt_target,sth_target);
end

function plot_panel_B(root_dir,wt,sth)
fig=figure('Color','w','Position',[60 60 1200 560],'Visible','off');
tl=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
runs={wt,sth}; names={'WT pistil','sth4 pistil'}; cols={[1.00 0.75 0.15],[0.85 0.15 0.12]};
plot_time=max(wt.t(end),sth.t(end));
for k=1:2
    r=runs{k}; ax=nexttile(tl); hold(ax,'on');
    [X,Y]=meshgrid(linspace(0,2300,280),linspace(0,240,90));
    [A,~]=get_signal_field_v7(X,Y,plot_time,wt.params_used);
    contourf(ax,X/1000,Y/1000,A,35,'LineStyle','none');
    colormap(ax,parula); caxis(ax,[0 10]);
    ox=arrayfun(@(o)o.pos(1),r.ovules)/1000;
    oy=arrayfun(@(o)o.pos(2),r.ovules)/1000;
    plot(ax,ox,oy,'m*','MarkerSize',9,'LineWidth',1.3);
    plot(ax,r.y(:,1)/1000,r.y(:,2)/1000,'-','Color',cols{k},'LineWidth',3);
    plot(ax,r.y(end,1)/1000,r.y(end,2)/1000,'o','MarkerFaceColor',cols{k}, ...
        'MarkerEdgeColor','w','MarkerSize',7);
    yline(ax,0.2,'k--','LineWidth',1.2);
    text(ax,0.03,0.78,names{k},'Units','normalized','FontWeight','bold', ...
        'Color','w','FontSize',10);
    xlim(ax,[0 2.3]); ylim(ax,[0 0.24]); box(ax,'on'); ylabel(ax,'y (mm)');
    if k==1, ax.XTickLabel=[]; else, xlabel(ax,'x (mm)'); end
end
export_publication_figure(fig,fullfile(root_dir,'outputs','figures','Figure6B_WT_vs_sth'));
end

function generate_movie(root_dir,wt,sth)
gif_path=fullfile(root_dir,'outputs','movies','MovieS2_WT_vs_sth.gif');
frame_path = [tempname(fullfile(root_dir,'outputs','movies')) '.png'];
frame_cleanup = onCleanup(@() remove_frame(frame_path));

tmax=max(wt.t(end),sth.t(end)); t_anim=linspace(0,tmax,60);
runs={wt,sth}; names={'WT pistil','sth4 pistil'}; cols={[1.00 0.75 0.15],[0.85 0.15 0.12]};
fig=figure('Color','w','Position',[40 40 1100 520],'Visible','off');
figure_cleanup = onCleanup(@() close(fig));
for fi=1:numel(t_anim)
    clf(fig); tl=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    for k=1:2
        r=runs{k}; ax=nexttile(tl); hold(ax,'on');
        [X,Y]=meshgrid(linspace(0,2300,220),linspace(0,240,70));
        [A,~]=get_signal_field_v7(X,Y,t_anim(fi),wt.params_used);
        if any(A(:))
            contourf(ax,X/1000,Y/1000,A,30,'LineStyle','none');
        else
            % The initial field is uniformly zero.
            palette = parula;
            ax.Color = palette(1,:);
        end
        colormap(ax,parula); caxis(ax,[0 10]);
        ox=arrayfun(@(o)o.pos(1),r.ovules)/1000;
        oy=arrayfun(@(o)o.pos(2),r.ovules)/1000;
        plot(ax,ox,oy,'m*','MarkerSize',8,'LineWidth',1.2);
        use=find(r.t<=min(t_anim(fi),r.t(end)),1,'last'); if isempty(use), use=1; end
        plot(ax,r.y(1:use,1)/1000,r.y(1:use,2)/1000,'-','Color',cols{k},'LineWidth',3);
        plot(ax,r.y(use,1)/1000,r.y(use,2)/1000,'o','MarkerFaceColor',cols{k}, ...
            'MarkerEdgeColor','w','MarkerSize',6);
        yline(ax,0.2,'k--','LineWidth',1.0);
        text(ax,0.02,0.77,sprintf('%s; t = %.2f h',names{k},t_anim(fi)), ...
            'Units','normalized','FontWeight','bold','Color','w');
        xlim(ax,[0 2.3]); ylim(ax,[0 0.24]); box(ax,'on'); ylabel(ax,'y (mm)');
        if k==1, ax.XTickLabel=[]; else, xlabel(ax,'x (mm)'); end
    end
    exportgraphics(fig,frame_path,'Resolution',100);
    im=imread(frame_path); [imind,cm]=rgb2ind(im,256);
    if fi==1
        imwrite(imind,cm,gif_path,'gif','Loopcount',inf,'DelayTime',0.08);
    else
        imwrite(imind,cm,gif_path,'gif','WriteMode','append','DelayTime',0.08);
    end
end
fprintf('[Movie S2] saved %s\n',gif_path);
end

function remove_frame(frame_path)
if isfile(frame_path), delete(frame_path); end
end

function idx=target_index(r)
if isempty(r.te), idx=NaN; return; end
d=arrayfun(@(o)hypot(r.y(end,1)-o.pos(1),r.y(end,2)-o.pos(2)),r.ovules);
[~,idx]=min(d);
end
