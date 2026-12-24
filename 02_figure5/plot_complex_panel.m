function plot_complex_panel(root,panel,runs,factor,wt_index)
% PLOT_COMPLEX_PANEL Time courses in Figure 5B, F and G.

if panel == 'B'
    boxsize = [378 357];
else
    boxsize = [369 356];
end
scale = 1.6;
sizepx = ceil(scale * boxsize + [202 140]);
f = figure('Visible','off','Color','white','Units','pixels', ...
    'Position',[25 45 sizepx],'Name',['Figure 5' panel],'NumberTitle','off', ...
    'PaperPositionMode','auto','MenuBar','figure','ToolBar','figure');

ax = axes('Parent',f,'Units','normalized','Position',[156 107 scale * boxsize]./[sizepx sizepx], ...
    'PositionConstraint','innerposition','PlotBoxAspectRatio',[boxsize 1], ...
    'Tag',['Figure5' panel],'FontName','Arial','FontUnits','pixels','FontSize',33, ...
    'XColor','k','YColor','k','TickDir','in','TickLength',[.014 .014], ...
    'LineWidth',1.8,'Box','off','Layer','top','NextPlot','add');
time_limit = 4;
xlim(ax,[0 time_limit]);
xticks(ax,0:.5:time_limit);
xtickangle(ax,0);
xlabel(ax,'Time/hr','FontName','Arial','FontUnits','pixels','FontSize',34);
if panel == 'B'
    r = runs{wt_index};
    y = [r.y(:,4:5) mean(r.y(:,6:7),2)];
    rgb = [.301 .745 .933; 0 .447 .741; .850 .325 .098];
    labels = {'C_{LTH}','C_{STH}','C_{LURE}'};
    for i = 1:3
        plot(ax,r.t,y(:,i),'Color',rgb(i,:),'LineWidth',4.1, ...
            'DisplayName',labels{i},'Tag',sprintf('series%d',i));
    end
    ylabel(ax,'Concentration/a.u.','FontName','Arial','FontUnits','pixels','FontSize',34);
    ylim(ax,[0 1]);
    yticks(ax,0:.2:1);
    yticklabels(ax,{'0','0.2','0.4','0.6','0.8','1.0'});
    set(ax,'XGrid','on','YGrid','on','XMinorGrid','on','YMinorGrid','on', ...
        'GridColor',[.5 .5 .5],'MinorGridColor',[.5 .5 .5], ...
        'GridAlpha',.12,'MinorGridAlpha',.07,'GridLineStyle','-','MinorGridLineStyle',':');
else
    rgb = [0 0 3;0 1 3;0 2 3;0 3 3;1 3 2;2 3 1;3 3 0;3 2 0;3 1 0]/3;
    for i = 1:9
        r = runs{i};
        last = numel(r.t);
        if panel == 'G'
            hit = find(r.y(:,2)>=180,1);
            if ~isempty(hit), last = hit; end
            y = r.y(:,6)-r.y(:,7);
        else
            y = mean(r.y(:,6:7),2);
        end
        plot(ax,r.t(1:last),y(1:last),'Color',rgb(i,:),'LineWidth',2.2, ...
            'DisplayName',sprintf('%.2f',factor(i)),'Tag',sprintf('series%d',i));
    end
    if panel == 'F'
        ylim(ax,[0 1]);
        yticks(ax,0:.1:1);
        label = 'C_{LURE}^{avg} (a.u.)';
    else
        ylim(ax,[0 .07]);
        yticks(ax,0:.01:.07);
        label = '\DeltaC_{LURE} (a.u.)';
    end
    ylabel(ax,label,'Interpreter','tex','FontName','Arial','FontUnits','pixels','FontSize',34);
end

lgd = legend(ax,'show');
set(lgd,'Box','off','FontName','Arial','FontUnits','points','FontSize',24, ...
    'Location','northwest','Interpreter','tex','Units','normalized');
if panel == 'B'
    lgd.ItemTokenSize = [64 32];
else
    lgd.Title.String = 'Fraction';
    lgd.Title.FontWeight = 'normal';
    lgd.ItemTokenSize = [78 29];
end
drawnow;
pos = lgd.Position;
p = ax.Position;
if panel == 'B'
    pos(4) = .60*p(4);
    pos(1:2) = [p(1)+.054*p(3),p(2)+.405*p(4)-pos(4)/2];
else
    pos(4) = .875*p(4);
    pos(1:2) = [p(1)+.12*p(3),p(2)+p(4)-pos(4)];
end
lgd.Position = pos;
drawnow;
export_publication_figure(f, fullfile(root,'outputs','figures',['Figure5' panel]));
end
