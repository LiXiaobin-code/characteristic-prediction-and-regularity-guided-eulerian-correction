function m=surface_mesh(root,kind)
data=load(fullfile(root,'mesh','surface.mat'),'p','t');
p=double(data.p); t=double(data.t); M=size(t,1); N=size(p,1);
m.kind=kind; m.p=p; m.t=t; m.M=M; m.N=N;
[m.x,m.n,m.H]=surface_map(p,kind);
if kind==2, m.x=p; end
X=p(t(:,1),:); Y=p(t(:,2),:); Z=p(t(:,3),:);
V=cross(Y-X,Z-X,2); s=vecnorm(V,2,2);
m.area=s/2; m.normal=V./s; m.center=(X+Y+Z)/3;
assert(all(sum(m.n(t(:,1),:).*m.normal,2)>0))
m.grad=cat(3,cross(m.normal,Z-Y,2)./s,cross(m.normal,X-Z,2)./s,cross(m.normal,Y-X,2)./s);
m.h=sqrt(mean(m.area)*4/sqrt(3));
m.r=max([vecnorm(X-m.center,2,2),vecnorm(Y-m.center,2,2),vecnorm(Z-m.center,2,2)],[],2);
m.nodeArea=accumarray(t(:),repmat(m.area,3,1),[N 1]);
a=reshape(t(:,[2 3 1]),[],1); b=reshape(t(:,[3 1 2]),[],1);
[~,~,e]=unique(min(a,b)+N*(max(a,b)-1));
L=accumarray(e,(1:3*M)',[],@min); R=accumarray(e,(1:3*M)',[],@max);
wall=L==R; ii=~wall;
assert(all(a(L(ii))==b(R(ii)) & b(L(ii))==a(R(ii))));
m.nb=zeros(M,3); m.nb(L(ii))=mod(R(ii)-1,M)+1; m.nb(R(ii))=mod(L(ii)-1,M)+1;
m.edge=reshape(e,M,3); m.L=L; m.R=R; m.wall=wall;
m.a=a(L); m.b=b(L); m.bd=false(N,1); m.bd([m.a(wall);m.b(wall)])=true;
m.len=vecnorm(p(m.a,:)-p(m.b,:),2,2);
assert((kind==2 && all(abs(p(m.bd,3))<1e-12)) || (kind==3 && ~any(wall)))
m.tree=createns(m.p,'NSMethod','kdtree');
m.cellTree=createns(m.center,'NSMethod','kdtree');
[m.st,r]=knnsearch(m.tree,m.center,'K',20);
m.rad=r(:,end);
m.z=surface_map(m.center,kind);
m.coreRadius=zeros(m.M,1);
for j=1:3
    m.coreRadius=max(m.coreRadius,vecnorm(p(t(:,j),:)-m.z,2,2));
end
m.coreRadius=m.coreRadius+eps(m.coreRadius);
m.tangent=Y-X; m.tangent=m.tangent./vecnorm(m.tangent,2,2);
m.transverse=cross(m.normal,m.tangent,2);
end
