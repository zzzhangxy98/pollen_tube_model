function plot_trajectory_panel(root,name,runs)
% PLOT_TRAJECTORY_PANEL Figure 5E at capture and Figure 6B at a common time.

n = numel(runs);
isFive = n == 3;
left = 90; top = 40; width = 960; height = 100;
if isFive
    W = 1260; H = 446; gap = 16;
else
    W = 1070; H = 374; gap = 8;
end
f = figure('Name',name,'NumberTitle','off','Color','w','Visible','off', ...
    'Units','pixels','Position',[40 70 W H],'PaperPositionMode','auto');
gold = [255 199 95]/255; red = [1 0 0];
[~,~,hae] = main_figure_config('fig5');
time = cellfun(@(r) r.t(end),runs);
if ~isFive, time(:) = max(time); end
% Evaluate the field at pixel centres. A continuous image beneath the
% vector paths avoids seams between adjacent filled contours in a PDF.
nx = 3264; ny = 340;
x = ((1:nx)-0.5)*2400/nx - 100;
y = ((1:ny)-0.5)*250/ny - 10;
[X,Y] = meshgrid(x,y);
colormap(f,parula(256));
pt = 72/get(groot,'ScreenPixelsPerInch');
for k = 1:n
    r = runs{k};
    color = gold;
    if isFive
        p = r.params_used;
    else
        p = runs{1}.params_used;
        if k == 2, color = red; end
    end
    position = [left/W (H-top-height-(k-1)*(height+gap))/H width/W height/H];
    a = axes('Parent',f,'Units','normalized','Position',position, ...
        'Tag',sprintf('row%d',k),'PositionConstraint','innerposition');
    hold(a,'on');
    amplitude = get_signal_field_v7(X,Y,time(k),p);
    field = imagesc(a,x([1 end])/1000,y([1 end])/1000,amplitude);
    a.YDir = 'normal';
    field.Tag = 'field';
    field.UserData = struct('time_hours',time(k));
    clim(a,[0 10]);
    patch(a,[0 1 1 0]*p.stigma_length/1000,[-.01 -.01 .24 .24], ...
        'k','FaceAlpha',.1,'EdgeColor','none','Tag','stigma');
    plot(a,[-.1 2.3],repmat(p.y_boundary/1000,1,2),'k--','LineWidth',4.2*pt,'Tag','boundary');
    ov = reshape([r.ovules.pos],2,[])/1000;
    plot(a,ov(1,:),ov(2,:),'m*','MarkerSize',28*pt,'LineWidth',3.5*pt,'Tag','ovules');
    plot(a,r.y(:,1)/1000,r.y(:,2)/1000,'-','LineWidth',8*pt,'Color',color,'Tag','trajectory');
    plot(a,r.y(end,1)/1000,r.y(end,2)/1000,'o','MarkerFaceColor',color, ...
        'MarkerEdgeColor','w','LineWidth',1.4*pt,'MarkerSize',27*pt,'Tag','endpoint');
    if isFive
        text(a,.205,.095,sprintf('%d HAE%c',hae(k),char(9792)), ...
            'Color','w','HorizontalAlignment','center','FontName','Arial', ...
            'FontSize',22*pt,'Interpreter','none','Tag','age');
    end
    set(a,'XLim',[-.1 2.3],'YLim',[-.01 .24],'DataAspectRatio',[1 1 1], ...
        'XTick',0:.5:2,'YTick',0:.1:.2,'YTickLabel',{'0','0.1','0.2'}, ...
        'XColor','k','YColor','k','TickDir','in','TickLength',[.010 .010], ...
        'FontName','Arial','FontSize',21*pt,'LineWidth',4.5*pt,'Box','off', ...
        'Layer','top','XGrid','on','YGrid','on','GridColor','k','GridAlpha',.04);
    if k<n, a.XTickLabel = {};
    else, a.XTickLabel = {'0','0.5','1.0','1.5','2.0'}; end
end
% Outer labels and legend are editable independently of the data axes.
u = axes('Parent',f,'Units','normalized','Position',[0 0 1 1],'Color','none', ...
    'XLim',[0 W],'YLim',[0 H],'YDir','reverse','Visible','off','Tag','labels');
hold(u,'on');
label = @(x,y,s,sz) text(u,x,y,s,'Interpreter','tex','FontName','Arial', ...
    'FontSize',sz*pt,'HorizontalAlignment','center','VerticalAlignment','middle');
label(left+140,top-21,'Stigma zone',23);
label(left+600,top-21,'Transmitting tract',23);
mid = top+(height*n+gap*(n-1))/2;
ylab = label(17,mid,'Position y/mm',22);
ylab.Rotation = 90;
label(left+width/2,2*mid-top+54,'Position x/mm',22);
if isFive
    x0 = 1153;
    plot(u,x0,67,'m*','MarkerSize',28*pt,'LineWidth',3.5*pt);
    label(x0,99,'Ovules',22);
    plot(u,x0+[-24 24],[182 182],'-','Color',gold,'LineWidth',8*pt);
    label(x0,213,'PT in WT pistil',22);
    xBar = [1097 1209]; yBar = [293 319];
    label(x0,339,'Concentration',22); label(x0,369,'of AtLURE1',22);
else
    y0 = 345;
    plot(u,27,y0,'m*','MarkerSize',26*pt,'LineWidth',3.5*pt);
    label(90,y0,'Ovules',22);
    plot(u,[153 193],[y0 y0],'-','Color',gold,'LineWidth',8*pt);
    label(284,y0,'PT in WT pistil',22);
    plot(u,[376 416],[y0 y0],'-','Color',red,'LineWidth',8*pt);
    label(518,y0,'PT in {\it sth4} pistil',22);
    xBar = [641 718]; yBar = [341 357];
    label(890,y0,'Concentration of AtLURE1',22);
end
image(u,'XData',xBar,'YData',yBar,'CData',repmat(reshape(parula(256),[1 256 3]),[12 1 1]));
label(xBar(1),yBar(1)-11,'0',16); label(xBar(2),yBar(1)-11,'10',16);
u.HitTest = 'off'; u.PickableParts = 'none';
drawnow;
export_publication_figure(f,fullfile(root,'outputs','figures',name));
end
