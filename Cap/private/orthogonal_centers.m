function m=orthogonal_centers(m)
p=m.p; t=m.t; G=m.grad; M=m.M;
x=p(t(:,1),:);
d2=sum((p(t(:,2),:)-x).^2,2); d3=sum((p(t(:,3),:)-x).^2,2);
z=(d2.*G(:,:,2)+d3.*G(:,:,3))/2;
lambda=zeros(M,3);
for j=1:3, lambda(:,j)=double(j==1)+sum(G(:,:,j).*z,2); end
w=zeros(m.N,1);
bad=find(min(lambda,[],2)<1e-6);
% Fine DistMesh needs more projection sweeps. Keep both original tolerances.
for it=1:8000
    if isempty(bad), break; end
    for cellId=bad'
        I=t(cellId,:);
        J=reshape(G(cellId,:,:),3,3);
        A=-.5*(J'*J);
        for k=1:3
            row=A(k,:); q=lambda(cellId,k)+row*w(I);
            if q<1e-6, w(I)=w(I)+row'*((2e-6-q)/(row*row')); end
        end
    end
    near=find(any(w(t)~=0,2));
    dz=zeros(numel(near),3);
    for j=1:3, dz=dz-.5*w(t(near,j)).*G(near,:,j); end
    val=lambda(near,:);
    for j=1:3, val(:,j)=val(:,j)+sum(dz.*G(near,:,j),2); end
    bad=near(min(val,[],2)<1e-6);
end
assert(isempty(bad),'No admissible interior power centers found.')
fprintf('Power centers  iterations <= %d  remaining=%d\n',it,numel(bad))
for j=1:3, z=z-.5*w(t(:,j)).*G(:,:,j); end
m.fvCenter=x+z; m.weight=w;
alt=2*m.area./m.len(m.edge);
m.dist=zeros(M,3);
for j=1:3
    m.dist(:,j)=alt(:,j).*(double(j==1)+sum(G(:,:,j).*z,2));
end
assert(all(m.dist>0,'all'))
ab=p(m.b,:)-p(m.a,:); tangent=ab./m.len;
L=mod(m.L-1,M)+1; R=mod(m.R-1,M)+1;
s=sum((m.fvCenter(L,:)-p(m.a,:)).*tangent,2);
defect=sum((m.fvCenter(L,:)-m.fvCenter(R,:)).*tangent,2);
m.orthDefect=max(abs(defect)./m.len);
assert(m.orthDefect<1e-10 && all(s>0 & s<m.len),'Nonorthogonal dual or exterior foot.')
m.gap=m.dist(m.L)+m.dist(m.R);
m.gap(m.wall)=m.dist(m.L(m.wall));
assert(all(m.gap>0))
end
