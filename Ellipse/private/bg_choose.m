function [owner,shift,short,reg,starts]=bg_choose(raw,c)
% Compare the same estimated s used for order selection. Only strong rows
% require the geometric support and weight tests on the target ellipse.
id=(1:c.N)'; reg=raw; shift=zeros(c.N,1); starts=c.orig;
label=initial_class(raw,c);
for r=1:c.maxShift
    for d=[-r r]
        j=1+mod(id-1+d,c.N);
        a=c.orig(j)+d;
        I=find(raw(j)>reg & a~=c.orig & a>=1-c.k & a<=0);
        ell=label(j(I)); strong=ell<=c.K;
        ok=~strong;
        rows=I(strong);
        ok(strong)=c.good(rows+c.N*(ell(strong)-1-c.K*a(rows)));
        I=I(ok);
        reg(I)=raw(j(I)); shift(I)=d; starts(I)=a(I);
    end
end
owner=initial_class(reg,c); rbf=owner<=c.K;
short=false(size(owner));
head=find(rbf & ~circshift(rbf,1));
for j=1:numel(head)
    ids=mod(head(j)-1+(0:3),c.N)+1;
    stop=find(~rbf(ids),1);
    if ~isempty(stop), short(ids(1:stop-1))=true; end
end
owner(short)=c.K+1;
weak=owner>c.K; starts(weak)=c.orig(weak); shift(weak)=0;
end

function owner=initial_class(s,c)
[rbf,dg,fv]=classify_s(s);
owner=c.K*ones(size(s));
owner(dg)=c.K+1; owner(fv)=c.K+2;
owner(rbf & s>3)=3;
owner(rbf & s>4)=2;
owner(rbf & s>5)=1;
end
