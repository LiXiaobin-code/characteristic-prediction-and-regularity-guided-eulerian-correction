function [s,flags,nIQR,audit]=native_regularity(u,C)
% 原生范数使用 20 点单位圆的 MEX 缓存，曲率搜索与分区保持原式。
% 分区和核阶使用同一场 s。未通过筛选的模板保留原来的光滑分值。
% Keep the native norm unscaled for the absolute 0.01 threshold.
u=u(:); N=numel(u);
assert(N==size(C.idx,1) && all(isfinite(u)))
s=C.smooth*ones(N,1); flags=zeros(N,1);
if C.accel
    [A,varying]=native20_mex(u,C.orig,C.triple);
    N4=A(:,2);
else
    N4=sample_norm(C,u,(1:N)',40);
    varying=any(u(C.idx)~=u(C.idx(:,1)),2);
end
sorted=sort(N4); pos=N*[.25;.75]+.5;
a=floor(pos); b=ceil(pos);
Q=sorted(b)-(sorted(b)-sorted(a)).*(b-pos);
gate=Q(2)+1.5*(Q(2)-Q(1));
iqrMask=N4>gate; nIQR=nnz(iqrMask);
keep=iqrMask & N4>.01;
J=find(keep & varying);
N41=sample_norm(C,u,J,41);
delta=log(N41)-log(N4(J));
% db = difference of constant-data log norms. dr = difference of
% -0.5 log(lambda_min) minus db on these same two kernel matrices.
assert(all(C.dr(J)>0) && all(isfinite(C.dr(J))))
rho=(delta-C.db(J))./C.dr(J);
ok=rho>.70;
I=J(ok); delta=delta(ok);
if nargout>=4
    audit=struct('N4',N4,'gate',gate,'keep',keep,'rho',nan(N,1),...
        'curvature_s',nan(N,1),'linear',false(N,1));
    audit.rho(J)=rho;
end
if isempty(I), return; end
assert(all(delta>0),'Nonpositive tail increment after spectral screening.')
% Use the existing Shu adaptive curvature search on the screened rows.
% 曲率估计已经换算为 s = nu + 0.5。
assert(C.D==2 && size(C.idx,2)==20)
S=C.S;
F=reshape(u(C.idx(I,:)),numel(I),20)';
scale=vecnorm(F,2,1)';
F(2:end,:)=F(2:end,:)-F(1,:);
B=S.probe(1:14*20,:)*F;
Y=reshape(.5*log(sum(reshape(B,20,[]).^2,1)),14,[])';
Y=[Y,log(N4(I)),log(N41(ok))];
assert(all(isfinite(Y),'all'))
s(I)=shu_search(S,F,scale,rho(ok),Y);
flags(I)=2;
assert(all(isfinite(s)))
if nargout>=4
    audit.curvature_s(I)=s(I);
    audit.linear(I)=s(I)==.6;
end
end

function val=sample_norm(C,u,I,ord)
k=size(C.idx,2); val=zeros(numel(I),1);
for first=1:4096:numel(I)
    block=first:min(first+4095,numel(I)); rows=I(block);
    F=reshape(u(C.idx(rows,:)),[],k)';
    F(2:end,:)=F(2:end,:)-F(1,:);
    B=reshape(C.S.Qdet(ord,:,:),k,k)*F;
    y=vecnorm(B,2,1)';
    val(block)=max(y,1e-150);
end
assert(all(isfinite(val)))
end
