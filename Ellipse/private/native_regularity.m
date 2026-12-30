function [s,flags,nIQR]=native_regularity(u,C)
% 20 点谱参考。先作 Shu 的三道筛选，再在通过的模板上确定曲率峰。
u=u(:); N=numel(u); allRows=(1:N)';
assert(N==size(C.idx,1) && C.D==2 && size(C.idx,2)==20 && all(isfinite(u)))
s=C.smooth*ones(N,1); flags=zeros(N,1);
% The grouped matrix product avoids materializing 4000 copies of 20 x 20 factors.
[B,varying]=detector_mex(u,C.idx,C.S.group,C.S.mid,allRows,3);
N4=max(vecnorm(B,2,1)',1e-150);
sorted=sort(N4); pos=N*[.25;.75]+.5;
a=floor(pos); b=ceil(pos);
Q=sorted(b)-(sorted(b)-sorted(a)).*(b-pos);
gate=Q(2)+1.5*(Q(2)-Q(1));
iqrMask=N4>gate; nIQR=nnz(iqrMask);
keep=iqrMask & N4>.01;
J=find(keep & varying);
if isempty(J), return; end
N41=sample_norm(C,u,J,41);
delta=log(N41)-log(N4(J));
% db = difference of constant-data log norms. dr = difference of
% -0.5 log(lambda_min) minus db on these same two kernel matrices.
assert(all(C.dr(J)>0) && all(isfinite(C.dr(J))))
rho=(delta-C.db(J))./C.dr(J);
ok=rho>.70;
I=J(ok); delta=delta(ok);
if isempty(I), return; end
assert(all(delta>0),'Nonpositive tail increment after spectral screening.')
% The two time levels use exactly the field used for the partition.
S=C.S; k=S.k; groups=S.group(I);
F=reshape(u(C.idx(I,:)),numel(I),k)';
scale=vecnorm(F,2,1)';
F(2:end,:)=F(2:end,:)-F(1,:);
F=reshape(F,k,1,[]);
B=pagemtimes(S.probe(:,:,groups),F);
Y=reshape(.5*log(sum(reshape(B,k,[]).^2,1)),14,[])';
Y=[Y,log(N4(I)),log(N41(ok))];
assert(all(isfinite(Y),'all'))
s(I)=bg_search(S,F,scale,rho(ok),Y,groups);
flags(I)=2;
assert(all(isfinite(s)))
end

function val=sample_norm(C,u,I,ord)
% N4 uses grouped factors, N4.1 has one factor per site.
if isempty(I), val=zeros(0,1); return; end
k=C.S.k;
F=reshape(u(C.idx(I,:)),numel(I),k)';
F(2:end,:)=F(2:end,:)-F(1,:);
if ord==40, A=C.S.mid(:,:,C.S.group(I)); else, A=C.S.high(:,:,I); end
B=pagemtimes(A,reshape(F,k,1,[]));
val=max(reshape(vecnorm(B,2,1),[],1),1e-150);
end
