function [y,face,bary,near,factor]=surface_feet(m,u,dt)
p=m.p; factor=ones(m.N,1);
V=repmat([1 -1 0],m.N,1);
flow=cross(m.n,V,2);
speed=8*u.*(1-u)./(4*u.^2+(1-u).^2).^2;
[y,direction]=surface_map(p-dt*(speed.*flow),3);
upstream=cross(direction,V,2);
upstream(speed<0,:)=-upstream(speed<0,:);
y(speed==0,:)=m.x(speed==0,:);
% Static velocity gives y=m.x. The number of Newton iterations can depend on
% moving rows. Require an identical projected direction as well as zero speed.
% The cache carries geometry only, never a trace, ownership or solution value.
persistent cache
reuse=false(m.N,1);
if m.kind==3 && isfield(m,'cacheStationary') && m.cacheStationary
    if isempty(cache) || ~isequal(m.p,cache.p) || ~isequal(m.t,cache.t)
        cache=struct('p',m.p,'t',m.t,'direction',nan(m.N,3),'near',zeros(m.N,1),...
            'face',zeros(m.N,1),'bary',zeros(m.N,3));
    end
    % The mesh is fixed for this run. Match the actual Newton output, normal
    % and orientation before reusing the donor lookup at the same vertex.
    if ~isfield(cache,'point'), cache.point=nan(m.N,3); cache.neg=false(m.N,1); end
    reuse=all(y==cache.point,2) & all(direction==cache.direction,2) & ...
        ((speed<0)==cache.neg) & cache.face>0;
end
J=find(~reuse); near=zeros(m.N,1);
if ~isempty(J), near(J)=knnsearch(m.tree,y(J,:)); end
face=zeros(m.N,1); bary=zeros(m.N,3);
if any(reuse)
    near(reuse)=cache.near(reuse);
    face(reuse)=cache.face(reuse);
    bary(reuse,:)=cache.bary(reuse,:);
end
for pass=[10 50]
    if isempty(J), break; end
    candidates=knnsearch(m.cellTree,y(J,:),'K',pass);
    best=-inf(numel(J),1); tie=-inf(size(best));
    for j=1:pass
        c=candidates(:,j); normal=m.normal(c,:);
        v=direction(J,:); den=sum(normal.*v,2);
        ok=den>1e-8; den(~ok)=1;
        X=y(J,:)-m.p(m.t(c,1),:);
        X=X-v.*(sum(X.*normal,2)./den);
        R=-upstream(J,:); R=R-v.*(sum(R.*normal,2)./den);
        B=zeros(numel(J),3); U=B;
        for l=1:3
            B(:,l)=double(l==1)+sum(X.*m.grad(c,:,l),2);
            U(:,l)=sum(R.*m.grad(c,:,l),2);
        end
        fit=min(B,[],2);
        U(B>1e-8)=Inf;
        score=fit+double(min(U,[],2)>=-1e-10 & fit>=-1e-9);
        key=m.center(c,:)*[1;sqrt(2);sqrt(3)];
        take=ok & (score>best+1e-12 | (abs(score-best)<=1e-12 & key>tie));
        tie(take)=key(take);
        best(take)=score(take); face(J(take))=c(take); bary(J(take),:)=B(take,:);
    end
    J=J(min(bary(J,:),[],2)<-1e-8 | face(J)==0);
end
assert(isempty(J),'A characteristic foot could not be located on the lifted mesh.')
% Cache the original barycentric data before the common normalization.
changed=~reuse;
if any(changed)
    cache.point(changed,:)=y(changed,:);
    cache.neg(changed)=speed(changed)<0;
    cache.direction(changed,:)=direction(changed,:);
    cache.near(changed)=near(changed);
    cache.face(changed)=face(changed);
    cache.bary(changed,:)=bary(changed,:);
end
bary(abs(bary)<1e-10)=0; bary=bary./sum(bary,2);
end
