function [work,history,pad]=bg_patch(old,pred,core,raw0,raw,Rpatch,c,A)
% Expand along the ellipse, then certify ten sites on either side of each face.
N=c.N; b=c.k/2;
assert(b==10 && c.K==4 && (c.supportMin==3 || c.supportMin==2.5))
work=core; history=struct(); pad=0;
if ~any(core), return; end
history.traces=nan(N,2,2); history.means=nan(N,2,2);
if c.supportMin==3
    clean=raw0>=3 & raw>=3;
else
    clean=raw0>2.5 & raw>2.5;
end
eligible=clean & ~core & old.owner<=c.K;
% Ball around each core site. An intersecting cell has its centre within
% Rpatch+h/2. Chord >= 2*b*sin(dtheta/2), ds <= a*dtheta.
reach=ceil(2*c.geo.a*asin(min(1,(Rpatch+c.h/2)/(2*c.geo.b)))/c.h);
id=find(core);
for j=-reach:reach
    other=1+mod(id-1+j,N);
    x=c.geo.edgeXY(other,:); e=c.geo.edgeXY(other+1,:)-x;
    d=c.X(id,:)-x;
    t=min(1,max(0,sum(d.*e,2)./sum(e.^2,2)));
    hit=sum((d-t.*e).^2,2)<=Rpatch^2;
    if any(hit)
        work(other(hit))=true;
        pad=max(pad,abs(j)+1);
    end
end
% pad reports geometric expansion only. A face needs at least b clean
% interior buffer sites in addition to the core.
work=work | circshift(work,1) | circshift(work,-1);
idx=mod((-b:N+b-1)',N)+1;
count=[0;cumsum(double(core(idx)))];
work=work | (count(2*b+2:end)>count(1:N));
if all(work), return; end

% Face f lies immediately before f. Its support is f-10:f+9.
idx=mod((-b:N+b-2)',N)+1;
count=[0;cumsum(double(eligible(idx)))];
ok=count(c.k+1:end)-count(1:N)==c.k;
first=find(~work & circshift(work,1)); last=find(~work & circshift(work,-1));
if last(1)<first(1), last=[last(2:end);last(1)+N]; end
for j=1:numel(first)
    faces=1+mod((first(j):last(j)+1)'-1,N);
    a=find(ok(faces),1,'first'); z=find(ok(faces),1,'last');
    if isempty(a) || z-a<b
        work(faces(1:end-1))=true;
    else
        work(faces(1:a-1))=true;
        work(faces(z:end-1))=true;
    end
end
if all(work), return; end
boundary=[work & ~circshift(work,1),work & ~circshift(work,-1)];
[inside,side]=find(boundary); direction=2*side-3;
support=1+mod(inside-1+direction.*(1-b:b),N);
assert(all(eligible(support),'all') && all(work(support(:,1:b)),'all') && ~any(work(support(:,b+1:end)),'all'))
donor=support(:,b+1); slot=find(boundary);
% Left boundary: exterior right trace, a=-9. Right boundary: exterior
% left trace, a=-10. The old level is the accepted order of the donor.
for time=1:2
    if time==1, u=old.values; level=double(old.owner(donor)); else, u=pred; level=ones(size(donor)); end
    for face=1:2
        table=3-face; a=table-11;
        for ell=1:c.K
            J=find(level==ell & side==face); if isempty(J), continue; end
            D=donor(J); idx=1+mod(D-1+a+(0:c.k-1),N);
            delta=reshape(u(idx),numel(D),c.k)-u(D);
            if face==1, W=A.r(D,:,ell,table); else, W=A.l(D,:,ell,table); end
            dest=slot(J)+(time-1)*2*N;
            history.traces(dest)=u(D)+sum(W.*delta,2);
            history.means(dest)=u(D)+sum(A.q(D,:,ell,table).*delta,2);
        end
    end
    assert(isequal(isfinite(history.traces(:,:,time)),boundary) && ...
           isequal(isfinite(history.means(:,:,time)),boundary))
end
assert(~any(core & ~work))
end
