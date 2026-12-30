function region_key(fig,rect,vertical)
ax=axes(fig,'Position',rect); axis(ax,[0 1 0 1]); axis(ax,'off')
colors=[222 233 242;0 120 111;250 128 36]/255;
labels={'RBF-FD','$P_1$-DG','$P_0$-FV'};
fontSize=12;
if ~vertical, fontSize=15; end
for j=1:3
    if vertical
        x=0; y=1-(j-.5)/3; w=.15; h=.14;
    else
        x=(j-1)/3; y=.5; w=.052; h=.35;
    end
    rectangle(ax,'Position',[x y-h/2 w h],'FaceColor',colors(j,:),'EdgeColor','none')
    text(ax,x+w*1.38,y,labels{j},'FontSize',fontSize,'VerticalAlignment','middle')
end
end
