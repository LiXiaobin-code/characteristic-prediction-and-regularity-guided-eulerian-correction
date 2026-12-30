function figure5(folder,referenceFile)
% The mass is integrated before any display clipping or logarithmic scaling.
root=fullfile(fileparts(fileparts(mfilename('fullpath'))),'Cyclide');
if nargin==0, folder=fullfile(root,'computed'); end
if nargin<2, referenceFile=fullfile(root,'reference','APcpWENO.mat'); end
load(fullfile(root,'mesh','surface.mat'),'p','t')
time=1:4;
uRef=read_cyclide_reference(referenceFile,p,time);
V=project_mesh(p,t,[47.5 46 0],810,3);
A=.5*vecnorm(cross(p(t(:,2),:)-p(t(:,1),:),p(t(:,3),:)-p(t(:,1),:),2),2,2);
M0=initial_mass;
refmap=hsv2rgb([linspace(2/3,0,21)' ones(21,2)]);
stops=[238 242 244;189 219 230;109 190 201;39 143 165;35 86 147; ...
       71 49 127;139 31 97;223 69 56;251 148 40;255 230 88]/255;
map=interp1(linspace(0,1,10),stops,linspace(0,1,4097));
labels={'Reference','$\varepsilon=10^{-2}$','$\varepsilon=10^{-5}$', ...
    '$\varepsilon=10^{-10}$','$\varepsilon=0$'};
fig=paper_figure(14.011,14.383);
for j=1:4
    ref=reshape(uRef(t(:),j),size(t));
    for k=0:4
        if k==0
            q=ref;
            value=sum(V.W.*ref(V.face,:),2);
            z=min(1,max(0,1+log10(max(1e-4,value))/4));
            idx=1+min(20,1+floor(20*z)); idx(value<1e-4)=1;
            rgb=refmap(idx,:);
            % Contours separate the reference bands only.
            band=zeros(V.size,'uint8'); band(V.I)=uint8(idx);
            b=band>0;
            line=false(V.size);
            line(2:end,:)=diff(double(band),1,1)~=0 & b(1:end-1,:) & b(2:end,:);
            line(:,2:end)=line(:,2:end) | (diff(double(band),1,2)~=0 & b(:,1:end-1) & b(:,2:end));
            line=conv2(double(line),[0 1 0;1 1 1;0 1 0],'same')>0;
            mask=line(V.I);
            rgb(mask,:)=repmat([8 22 42]/255,nnz(mask),1);
            sub='\mathrm{ref}';
        else
            q=cyclide_frame(folder,t,k,time(j));
            % Interpolate the signed difference on each face before taking |.|.
            value=abs(sum(V.W.*(q(V.face,:)-ref(V.face,:)),2));
            z=min(1,max(0,1+log10(max(1e-4,value))/4));
            rgb=map(1+round(4096*z),:);
            sub='h';
        end
        ax=panel(fig,[.0421+(j-1)*.2157 .8075-k*.1946 .1988 .1595],V,rgb);
        if k==0
            title(ax,sprintf('$t=%d$',time(j)),'Interpreter','latex','FontSize',18,'Visible','on')
        end
        if j==1
            text(ax,-.098,.5,labels{k+1},'Units','normalized','Rotation',90, ...
                'HorizontalAlignment','center','FontSize',17)
        end
        delta=A'*mean(q,2)-M0;
        expo=floor(log10(abs(delta)));
        if delta==0, expo=0; end
        str=sprintf('$M_{%s}(%d)=M(0)%+.2f\\times10^{%d}$',sub,time(j),delta/10^expo,expo);
        text(ax,.5,-.059,str,'Units','normalized','HorizontalAlignment','center','FontSize',14.6)
    end
end
scale_bar(fig,[.906 .808 .014 .158],refmap,true,'$u_{\mathrm{ref}}$')
scale_bar(fig,[.906 .030 .014 .742],map,true,'$|u_h^\varepsilon-u_{\mathrm{ref}}|$')
write_pdf(fig,'fig05_cyclide_solution')
end
