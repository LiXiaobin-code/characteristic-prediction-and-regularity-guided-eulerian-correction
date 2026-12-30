function [y,face,bary,near,factor]=surface_feet(m,u,dt)
p=m.p; factor=ones(m.N,1);
assert(m.kind==2)
% RK1 in ambient space followed by closest-point projection.
k1=cap_velocity(p,m.delta);
y=cap_closest(p-dt*k1);
assert(all(y(~m.bd,3)>0))
y(m.bd,:)=p(m.bd,:);
% Unit interior factor, no compression weight. Prescribed zero boundary data.
factor(m.bd)=0;
upstream=cap_velocity(y,m.delta);
direction=y;
near=knnsearch(m.tree,y);
face=zeros(m.N,1); bary=zeros(m.N,3);
J=(1:m.N)';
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
bary(abs(bary)<1e-10)=0; bary=bary./sum(bary,2);
end

function x=cap_closest(Y)
axes2=[2 1.4 1.6].^2; lambda=zeros(size(Y,1),1);
for j=1:12
    den=axes2+lambda;
    x=Y.*(axes2./den);
    t=x.^2./axes2; F=sum(t,2)-1;
    if max(abs(F))<8*eps, return; end
    lambda=lambda+F./(2*sum(t./den,2));
end
error('Ellipsoid closest-point iteration failed.')
end
