function figure4(folder)
% Upper ellipsoid. The view is below the equator.
root = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Cap');
if nargin==0, folder=fullfile(root,'computed'); end
load(fullfile(root,'mesh','surface.mat'),'p','t')
V=project_mesh(p,t,[62 -16 -15],1250);
times=[0 .2 .3 .5]; dt=.01;
map=hsv2rgb([linspace(2/3,0,20)' ones(20,2)]);
% The light source only changes the surface shading.
I=t(V.face,:);
X=V.W(:,1).*p(I(:,1),:)+V.W(:,2).*p(I(:,2),:)+V.W(:,3).*p(I(:,3),:);
normal=X./[2 1.4 1.6].^2;
normal=(normal./vecnorm(normal,2,2))*V.R;
normal(normal(:,3)<0,:)=-normal(normal(:,3)<0,:);
key=max(0,normal*[-.4;.53;.75]);
fill=max(0,normal*[.76;.20;.62]);
light=.665+.29*key+.088*fill;
shine=@(x,y,a,b) exp(-.5*(((normal(:,1)-x)/a).^2+((normal(:,2)-y)/b).^2));
spec=.015+.22*shine(-.34,.63,.29,.235)+.29*shine(-.36,.64,.108,.088) ...
    +.135*shine(.76,.38,.14,.31)+.095*(1-min(1,normal(:,3))).^2.4;
fig=paper_figure(14,4.83);
for j=1:4
    n=round(times(j)/dt);
    D=load(fullfile(folder,sprintf('step%03d.mat',n)));
    assert(D.step==n && isequal(size(D.q),size(t)))
    value=sum(V.W.*D.q(V.face,:),2);
    pigment=map(1+min(19,floor(20*max(0,value))),:);
    rgb=light.*pigment+spec.*[.73 .92 1].*(1-.65*pigment);
    rgb(:,2)=rgb(:,2)+.103*light.*pigment(:,3).*(1-pigment(:,2));
    x=.008+.216*(j-1);
    a=panel(fig,[x .488 .213 .442],V,rgb);
    line(a,V.rim(:,1),V.rim(:,2),'Color',[.93 .97 1],'LineWidth',.55)
    title(a,sprintf('$t=%g$',times(j)),'Interpreter','latex','FontSize',15,'Visible','on')
    rgb=partition_rgb(V,p,t,D.owner,true);
    b=panel(fig,[x .022 .213 .442],V,rgb);
    line(b,V.rim(:,1),V.rim(:,2),'Color',[.28 .38 .46],'LineWidth',.55)
end
scale_bar(fig,[.885 .52 .014 .377],map,false,'$u_h$')
region_key(fig,[.88 .085 .118 .295],true)
write_pdf(fig,'fig04_cap')
end
