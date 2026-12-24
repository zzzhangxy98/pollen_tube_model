function export_publication_figure(fig,base_path)
% EXPORT_PUBLICATION_FIGURE Save editable, vector, and 600-dpi raster copies.

savefig(fig,[base_path '.fig']);
exportgraphics(fig,[base_path '.pdf'],'ContentType','vector');
exportgraphics(fig,[base_path '.png'],'Resolution',600);
print(fig,[base_path '.svg'],'-dsvg');
close(fig);
end
