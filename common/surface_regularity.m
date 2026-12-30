function s=surface_regularity(u,C)
% Surface Sobolev order. Both tail slopes use the same 40-point stencil.
N=numel(u); s=C.smooth*ones(N,1);
N4=norm_at(C,u,(1:N)',40);
sorted=sort(N4); pos=N*[.25;.75]+.5;
a=floor(pos); b=ceil(pos);
Q=sorted(b)-(sorted(b)-sorted(a)).*(b-pos);
gate=Q(2)+1.5*(Q(2)-Q(1));
J=find(N4>gate & N4>.01);
if isempty(J), return, end
data=reshape(u(C.idx(J,:)),numel(J),[]);
J=J(any(data~=data(:,1),2));
N41=norm_at(C,u,J,41);
rho=(log(N41)-log(N4(J))-C.db(J))./C.dr(J);
keep=rho>.70;
I=J(keep); rho=rho(keep);
low=log(norm_at(C,u,I,1));
hi=log(N4(I)); tail=log(N41(keep));
for first=1:2048:numel(I)
    block=first:min(first+2047,numel(I)); ii=I(block);
    F=reshape(u(C.idx(ii,:)),[],40)';
    X=permute(reshape(C.p(reshape(C.idx(ii,:),[],1),:),numel(ii),40,3),[2 3 1]);
    s(ii)=surface_peak40(X,F,C.alpha,ii,rho(block),low(block),hi(block),tail(block),C.refineThresholds);
end
assert(all(isfinite(s)) && all(s>=1.1 & s<=5.1))
end

function val=norm_at(C,u,I,ord)
k=40; val=zeros(numel(I),1);
slot=1+(ord>=40)+(ord==41);
for first=1:4096:numel(I)
    block=first:min(first+4095,numel(I));rows=I(block);
    F=reshape(u(C.idx(rows,:)),[],k)';
    F(2:end,:)=F(2:end,:)-F(1,:);
    active=any(F(2:end,:)~=0,1);
    y=abs(F(1,:))'.*C.anchor(rows,slot);
    if any(active)
        Q=C.map{slot}.Data.H(:,rows(active));
        A=zeros(k*k,nnz(active));A(C.pack,:)=Q;
        B=pagemtimes(reshape(A,k,k,[]),reshape(F(:,active),k,1,[]));
        y(active)=reshape(vecnorm(B,2,1),[],1);
    end
    val(block)=max(y,1e-150);
end
assert(all(isfinite(val)))
end
