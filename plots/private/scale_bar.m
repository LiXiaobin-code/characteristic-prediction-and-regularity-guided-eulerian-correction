function scale_bar(fig,rect,map,logscale,label)
ax=axes(fig,'Position',rect);
n=size(map,1);
image(ax,[0 1],[.5/n 1-.5/n],reshape(map,n,1,3))
set(ax,'YDir','normal','YAxisLocation','right','XTick',[], ...
    'TickLabelInterpreter','latex','FontSize',11,'YLim',[0 1],'Layer','top')
if logscale
    ticks=0:.25:1;
    if n==21, ticks=([1 6 11 16 21]-.5)/21; end
    set(ax,'YTick',ticks,'YTickLabel',compose('$10^{%d}$',-4:0),'FontSize',13,'TickDir','out');
else
    set(ax,'YTick',0:.2:1);
end
ylabel(ax,label,'Interpreter','latex','FontSize',14)
end
