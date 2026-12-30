function m=surface_stencils(m,root)
% The order within each stencil matters for the triangular norm factors.
mesh=fullfile(root,'mesh');
% Store successive column differences as int32 to compress the index arrays.
A=load(fullfile(mesh,'detector.mat'));
D=load(fullfile(mesh,'laplacian.mat'));
ids=cumsum(double(A.increments),2);
m.fd=cumsum(double(D.increments),2);
m.k=size(m.fd,2);
clear A D
assert(isequal(size(ids),[m.N 40]) && all(any(ids==(1:m.N)',2)))
assert(size(m.fd,1)==m.N && all(m.fd(:,1)==(1:m.N)'))
R=zeros(m.N,1);
for j=1:40
    R=max(R,vecnorm(m.p(ids(:,j),:)-m.p,2,2));
end
m.detRadius=R;
m.fdRadius=vecnorm(m.p(m.fd(:,end),:)-m.p,2,2);
m.cache.idx=ids;
m.cache.p=m.p;
% Scale the reference 20-point circle stencil to the median radius here.
h=2*pi/20000;
if m.kind==3
    calibration=.02;     % Dupin cyclide
else
    calibration=.01;     % ellipsoidal cap
end
m.cache.alpha=calibration*sin(5*h)/(sin(h/2)*median(R));
m.cache.refineThresholds=(m.kind==2);
m.cache.smooth=5.1;
m.cache.pack=find(tril(true(40)));

% Candidate centres containing the target, ordered by distance and then index.
pairs=cell(40,1);
for j=1:40
    target=ids(:,j);
    d=vecnorm(m.p(target,:)-m.p,2,2);
    radius=R(target);
    if m.kind==2, radius=min(radius,m.fdRadius(target)); end
    I=find(d>0 & d<=m.shiftFraction*radius);
    if m.kind==2, I=I(any(m.fd(I,:)==target(I),2)); end
    pairs{j}=[target(I) d(I) I];
end
P=sortrows(vertcat(pairs{:}),[1 2 3]);
count=accumarray(P(:,1),1,[m.N 1]);
col=(1:size(P,1))'-repelem(cumsum(count)-count,count);
m.candidate=zeros(m.N,max(col),'int32');
m.candidate(P(:,1)+(col-1)*m.N)=int32(P(:,3));
end
