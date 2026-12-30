function figure6(folder)
root=fullfile(fileparts(fileparts(mfilename('fullpath'))),'Cyclide');
if nargin==0, folder=fullfile(root,'computed'); end
load(fullfile(root,'mesh','surface.mat'),'p','t')
V=project_mesh(p,t,[47.5 46 0],1200,3);
% Interpolate lighting on the surface. Cell labels remain constant per face.
[~,normal]=surface_map(p,3);
normal=normal*V.R;
lamp=[.42;.30;.85]; lamp=lamp/norm(lamp);
cosine=max(0,normal*lamp);
diffuse=min(1,.7+.8*cosine);
specular=.72*max(0,2*cosine.*normal(:,3)-lamp(3)).^15;
nodes=t(V.face,:);
V.shade=.68+.32*sum(V.W.*diffuse(nodes),2);
V.shine=.08*sum(V.W.*specular(nodes),2);
clear nodes
palette=[222 233 242;0 120 111;250 128 36]/255;
fig=paper_figure(13.2,6.25);
cases=[1 4];
labels={'$\varepsilon=10^{-2}$','$\varepsilon=0$'};
for j=1:4
    for k=1:2
        [~,owner]=cyclide_frame(folder,t,cases(k),j);
        labelsOnFaces=owner(V.face);
        region=1+double(labelsOnFaces==4)+2*double(labelsOnFaces==5);
        rgb=palette(region,:).*V.shade+V.shine;
        ax=panel(fig,[.094+.226*(j-1) .525-.406*(k-1) .215 .378],V,rgb);
        if k==1
            title(ax,sprintf('$t=%d$',j),'FontSize',19,'Interpreter','latex','Visible','on')
        end
        if j==1
            text(ax,-.045,.5,labels{k},'Units','normalized','HorizontalAlignment','right','FontSize',17)
        end
    end
end
region_key(fig,[.283 .003 .545 .088],false)
write_pdf(fig,'fig06_cyclide_partition')
end
