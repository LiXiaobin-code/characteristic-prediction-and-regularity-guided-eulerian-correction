function ax = panel(fig,rect,V,rgb)
im=255*ones(prod(V.size),3,'uint8');
if V.ss==1
    rgb(V.edge,:)=.5*rgb(V.edge,:)+.5*[.29 .38 .45];
elseif ~isfield(V,'shade')
    rgb(V.edge,:)=repmat([90 112 130]/255,nnz(V.edge),1);
end
im(V.I,:)=uint8(255*rgb);
ax=axes(fig,'Position',rect);
im=reshape(im,[V.size 3]);
if V.ss>1
    % Filter the rendered pixels without smoothing across cell traces.
    V.size=V.size/V.ss;
    im=downsample_rgb(im,V.size,V.ss);
end
image(ax,im)
axis(ax,'image','off'); set(ax,'YDir','normal')
if ~isfield(V,'rim')
    hold(ax,'on')
    origin=[.883*V.size(2) .847*V.size(1)];
    for j=1:3
        v=.075*V.size(2)*V.R(j,1:2);
        plot(ax,origin(1)+[0 v(1)],origin(2)+[0 v(2)],'Color',[.15 .24 .33],'LineWidth',.55)
        symbols={'$x$','$y$','$z$'};
        text(ax,origin(1)+1.43*v(1),origin(2)+1.43*v(2),symbols{j}, ...
            'FontSize',8,'HorizontalAlignment','center')
    end
end
end
