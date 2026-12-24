function [wt,sth] = run_figure6(root_dir)
% RUN_FIGURE6 Reproduce Figure 6B and the model animation, Movie S2.
if nargin<1, root_dir=setup_paths(); end

fprintf('\n[Figure 6] Running WT and sth at 24 HAE...\n');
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
HAE_hours=[24;24];
t_phase2_hours=[wt.ovules(1).t_mature;sth.ovules(1).t_mature];
summary=table(genotype,arrived,target,final_time,final_x_um,final_y_um,HAE_hours,t_phase2_hours);
writetable(summary,fullfile(root_dir,'outputs','tables','Figure6_WT_sth_summary.csv'));
palette=parula(256);
save(fullfile(root_dir,'outputs','data','Figure6_WT_sth_results.mat'), ...
    'wt','sth','summary','palette','-v7');

plot_trajectory_panel(root_dir,'Figure6B',{wt,sth});
generate_movie(root_dir,wt,sth);
fprintf('[Figure 6] PASS: WT -> ovule %d; sth -> ovule %d\n',wt_target,sth_target);
end

function generate_movie(root_dir,wt,sth)
% Both pistils share the same field and simulation clock.
assert(isequal(wt.ovules,sth.ovules) && ...
    wt.params_used.diffusion_tau == sth.params_used.diffusion_tau);
runs={wt,sth};
tend=max(wt.t(end),sth.t(end));
% Keep the 60 reference samples and interleave one frame per interval.
tt=linspace(0,tend,119);
tt(1:2:end)=linspace(0,tend,60);
frame_rate=12.5;
stub=fullfile(root_dir,'outputs','movies','MovieS2');
[X,Y]=meshgrid(linspace(0,2300,220),linspace(0,240,70));
ov=vertcat(wt.ovules.pos)/1000;
cmap=parula(256);
levels=linspace(0,10,256);
names={'WT pistil','\itsth4\rm pistil'};
colors={[1 .75 .15],[.85 .15 .12]};
fig=figure('Visible','off','Color','w','Units','pixels','Position',[10 10 1200 660],...
    'PaperUnits','inches','PaperPosition',[0 0 12 6.6],'PaperSize',[12 6.6],'InvertHardcopy','off','Renderer','opengl');
clean=onCleanup(@()close(fig));
colormap(fig,cmap);
titleax=axes(fig,'Position',[0 0 1 1],'XLim',[0 1200],'YLim',[0 660],'Visible','off');
ink=[.09 .16 .24];
label=@(x,y,str,sz,w) text(titleax,x,y,str,'FontName','Arial','FontSize',sz,'FontWeight',w,'Color',ink,'VerticalAlignment','middle');
label(91,621,'24 HAE',16,'bold');
timeText=label(240,621,'Time   0.00 h',15,'normal');
label(551,621,'AtLURE1 field (a.u.)',13,'normal');
leg=axes(fig,'Units','normalized','Position',[755 621 415 15]./[1200 660 1200 660]);
imagesc(leg,[0 10],[0 1],levels);caxis(leg,[0 10]);
set(leg,'FontName','Arial','FontSize',10,'XLim',[0 10],'XTick',0:1:10,'YTick',[],'TickDir','out','TickLength',[.008 .008],'Box','off','XColor',ink);
ax=gobjects(2,1);field=gobjects(2,1);lines=gobjects(2,1);tips=gobjects(2,1);
for g=1:2
    ax(g)=axes(fig,'Units','normalized','Position',[91 335-(g-1)*263 1078 241]./[1200 660 1200 660]); hold(ax(g),'on');
    set(ax(g),'YDir','normal','XLim',[-.02 2.3],'YLim',[-.01 .24],'XTick',0:.5:2,'YTick',[0 .1 .2],...
      'CLim',[0 10],'Color',cmap(1,:),'LineWidth',.85,'Box','on','Layer','top','FontName','Arial','FontSize',12,...
      'XColor',ink,'YColor',ink,'TickDir','out','TickLength',[.005 .005]);
    ylabel(ax(g),'y (mm)','FontName','Arial','FontSize',13);
    if g==2,xlabel(ax(g),'x (mm)','FontSize',13);else,ax(g).XTickLabel={};end
    plot(ax(g),[0 2.3],[.2 .2],'--','LineWidth',1.25,'Color',[.07 .055 .175]);
    plot(ax(g),ov(:,1),ov(:,2),'m*','MarkerSize',11,'LineWidth',1.8);
    text(ax(g),.045,.155,names{g},'FontName','Arial','FontSize',14,'FontWeight','bold','Color','white');
    lines(g)=plot(ax(g),NaN,NaN,'-','LineWidth',3.2,'Color',colors{g});
    tips(g)=plot(ax(g),NaN,NaN,'o','MarkerFaceColor',colors{g},'MarkerEdgeColor','w','MarkerSize',7.5,'LineWidth',.9);
end

profiles=VideoWriter.getProfiles();
write_mp4=any(strcmp({profiles.Name},'MPEG-4'));
if write_mp4
    video=VideoWriter([stub '.mp4'],'MPEG-4');
    video.Quality=98;
    video.FrameRate=frame_rate;
    open(video);
    video_cleanup=onCleanup(@()close(video));
else
    fprintf('[Movie S2] MPEG-4 unavailable. Exporting GIF only.\n');
end

tabledata=zeros(numel(tt),8);
for i=1:numel(tt)
    t=tt(i);
    A=get_signal_field_v7(X,Y,t,wt.params_used);
    tabledata(i,1:2)=[i,t];
    for g=1:2
        % Draw the pre-existing field from the first frame.
        if isgraphics(field(g)), delete(field(g)); end
        if any(A(:)>0)
            [~,field(g)]=contourf(ax(g),X/1000,Y/1000,A,30,'LineStyle','none');
            uistack(field(g),'bottom');
        end
        % After capture, the tip stays at its final position.
        z=runs{g};
        last=find(z.t<=t,1,'last');
        q=z.y(1:last,1:2)/1000;
        tabledata(i,3*g:3*g+2)=[last q(end,:)];
        set(lines(g),'XData',q(:,1),'YData',q(:,2));
        set(tips(g),'XData',q(end,1),'YData',q(end,2));
    end
    timeText.String=sprintf('Time   %.2f h',t);
    drawnow;
    im=print(fig,'-RGBImage','-r100','-opengl');
    if write_mp4, writeVideo(video,im); end
    [ind,map]=rgb2ind(im,256,'nodither');
    if i==1
        imwrite(ind,map,[stub '.gif'],'gif','Loopcount',inf,'DelayTime',1/frame_rate);
    else
        imwrite(ind,map,[stub '.gif'],'gif','WriteMode','append','DelayTime',1/frame_rate);
    end
end
assert(isequal(tabledata(end,[3 6]),[numel(wt.t) numel(sth.t)]));
frames=array2table(tabledata,'VariableNames', ...
    {'frame','time_h','WT_index','WT_x_mm','WT_y_mm','sth4_index','sth4_x_mm','sth4_y_mm'});
writetable(frames,fullfile(root_dir,'outputs','tables','MovieS2_frames.csv'));
fprintf('[Movie S2] %d frames at %.1f fps.\n',numel(tt),frame_rate);
end

function idx=target_index(r)
if isempty(r.te), idx=NaN; return; end
d=arrayfun(@(o)hypot(r.y(end,1)-o.pos(1),r.y(end,2)-o.pos(2)),r.ovules);
[~,idx]=min(d);
end
