function [u,widths,extr,maxnorm,valid,starts]=bg_old_value(old,c,A,donor,d,t,n,level)
% Evaluate fixed CP feet from the accepted old state. Every strong donor
% uses a contiguous support, with the centred support tried first if clean.
q=old.values;
if nargin<8, level=ones(size(donor)); end
types=double(level(:)); weak=old.owner(donor)>c.K;
assert(isequal(size(types),size(donor)) && all(types>=1 & types<=c.K & types==fix(types)))
widths=zeros(size(donor)); starts=widths; extr=false(size(donor));
u=nan(size(donor)); maxnorm=0;
J=donor(weak);
u(weak)=old.modes(J,1)+2*d(weak).*old.modes(J,2);
B=old.blocks(donor,:);
left=B(:,3); right=B(:,4);
center=-9-double(d<0);
free=~weak & left>=-center & right>=center+c.k-1;
fast=free & types==1;
for a=[-10 -9]
    J=find(fast & center==a);
    if isempty(J), continue; end
    if a==-10, R=A.regLeft; else, R=A.regRight; end
    [v,norm1,ok]=bg_full_feet(q,c,R,donor(J),t(J),n(J),a);
    chosen=J(ok); u(chosen)=v(ok);
    widths(chosen)=c.k; starts(chosen)=a;
    maxnorm=max(maxnorm,norm1);
end

% Search by decreasing width. Use the shifted block preference only for
% full-width rows where the displacement-centred stencil is not clean.
% A donor at a strong/weak interface may extrapolate by at most half a cell.
pending=find(~weak & widths==0);
for k=c.k:-1:4
    if isempty(pending), break; end
    J=pending(B(pending,1)>=k);
    if isempty(J), continue; end
    x=d(J); edge=(right(J)==0 & x>0) | (left(J)==0 & x<0);
    nominal=-floor((k-1)/2)*ones(size(J));
    nominal(x<0)=1-k-nominal(x<0);
    low=max(max(1-k,-left(J)),nominal-c.footRadius);
    high=min(min(0,right(J)-k+1),nominal+c.footRadius);
    low=max(low,ceil(x-.5*(k-1)-c.footRadius));
    high=min(high,floor(x-.5*(k-1)+c.footRadius));
    low(~edge)=max(low(~edge),ceil(x(~edge))-k+1);
    high(~edge)=min(high(~edge),floor(x(~edge)));
    pref=nominal;
    if k==c.k
        other=~free(J);
        pref(other)=B(J(other),2);
    end
    % Closest start to the preferred one. In the reflected frame a tie
    % goes first to the lower offset, as in the Shu one-sided search.
    candidate=(1-k):0;
    score=2*abs(candidate-pref)+double((x>=0 & candidate>pref) | (x<0 & candidate<pref));
    score(candidate<low | candidate>high)=Inf;
    if k==c.k
        score(fast(J) & candidate==center(J))=Inf; % already tried this row
    end
    [score,rank]=sort(score,2);
    for attempt=1:k
        todo=find(widths(J)==0 & isfinite(score(:,attempt)));
        if isempty(todo), break; end
        offsets=rank(todo,attempt)-k;
        code=offsets+c.k*(types(J(todo))-1);
        for key=unique(code)'
            rows=find(code==key); sel=todo(rows); I=J(sel);
            a=offsets(rows(1)); ell=types(I(1)); D=donor(I);
            R=bg_system(c,D,a,k,c.nuLib(ell));
            w=reshape(bg_cardinal(R,t(I),n(I)),k,[])';
            wn=sum(abs(w),2);
            ok=isfinite(wn) & wn>0 & wn<10;
            if ~any(ok), continue; end
            idx=1+mod(D(ok)-1+a+(0:k-1),c.N);
            value=q(D(ok))+sum(w(ok,:).*(reshape(q(idx),nnz(ok),k)-q(D(ok))),2);
            assert(all(isfinite(value)))
            chosen=I(ok); u(chosen)=value;
            widths(chosen)=k; starts(chosen)=a; extr(chosen)=edge(sel(ok));
            maxnorm=max(maxnorm,max(wn(ok)));
        end
    end
    pending=pending(widths(pending)==0);
end
valid=isfinite(u) & (weak | widths>=4);
assert(maxnorm<10 && all(widths(weak)==0) && all(abs(d(extr))<=.5+1e-12))
if nargout<5, assert(all(valid),'No admissible reference support at a Burgers foot.'); end
end
