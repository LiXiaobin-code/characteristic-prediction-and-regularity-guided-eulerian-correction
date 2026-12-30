function [patch,info]=bg_weak(old,history,work,owner,cfg)
% 椭圆弦单元上的 Burgers 局部校正。沿用 shu_weak 的分区、时间格式及交界通量约定。
% patch 按 find(work) 排列。P1 的 u=q+b*xi，xi 属于 [-1,1]，P0 只保留 q。
% history.traces 和 history.means 下标依次为内侧单元、左/右面、旧层/预测层。
ids=find(work(:)); n=numel(ids); N=numel(work);
patch=zeros(n,2);
info=struct('max_res',0,'max_it',0,'balance',0,'row_defect',0, ...
    'faces',zeros(0,5),'budget',zeros(n,5),'cfl',0);
if n==0, return; end

%% 非均匀质量、周期邻接和补丁初值
h=cfg.chord(ids);
M=cfg.substeps; dt=cfg.dt/M;
c=dt./h;
lambda=cfg.epsilon*dt; mu=lambda/min(h)^2;
sigma=4;
assert(all(c>0) && mu>=0 && M==floor(M),'单元 %d 子步参数错误。',ids(1));
local=zeros(N,1); local(ids)=1:n;
left=local(mod(ids-2,N)+1);
right=local(mod(ids,N)+1);
L=find(left==0); R=find(right==0);
i=find(right~=0); j=right(i);
left(L)=L; right(R)=R;          % 占位，人工边界通量另用给定外迹
% 核心中 5 为 DG，6 为 FV。缓冲单元临时用 DG，写回时仍取强解。
dg=reshape(owner(ids)~=6,[],1); fv=~dg;
q=old.modes(ids,1); b=old.modes(ids,2);
b(fv)=0; q0=q;

%% 固定面上的外迹和限制器所用外邻均值，时间端点取旧层与第一次预测
theta=(0:M)/M;
gL=(1-theta).*history.traces(ids(L),1,1)+theta.*history.traces(ids(L),1,2);
gR=(1-theta).*history.traces(ids(R),2,1)+theta.*history.traces(ids(R),2,2);
mL=(1-theta).*history.means(ids(L),1,1)+theta.*history.means(ids(L),1,2);
mR=(1-theta).*history.means(ids(R),2,1)+theta.*history.means(ids(R),2,2);
assert(all(isfinite([gL;gR;mL;mR]),'all'),'单元 %d 所在补丁外迹非有限。',ids(1));

% Use the MEX for the original small-mu implicit iteration. Larger mu keeps
% the MATLAB Cholesky path. The same conservation checks apply to both.
mixed=xor(dg(i),dg(j));
stage2=dg & dg(right);
direct=mu>=.005;
cfl=dt/min(h)*max([0;abs(gL(:));abs(gR(:))]);
if ~direct && exist('bg_weak_mex','file')==3 && N>1
    [q,b,budget,net,maxRes,maxIt,cfl]=bg_weak_mex(q,b,dg,left,right,stage2, ...
        gL,gR,mL,mR,c,lambda,h,sigma,M,dt,cfl);
else
%% 内面导通率。DG-DG 的平均导数为 b_i/h_i+b_j/h_j。
both=dg(i)&dg(j);
trans=2./(h(i)+h(j));
trans(both)=sigma*trans(both);
trans(mixed)=2./(h(i(mixed)).*fv(i(mixed))+h(j(mixed)).*fv(j(mixed)));
leftFV=L(fv(L));
if direct
    [A,loadBC]=joint_diffusion(h,dg,i,j,L,R,both,trans,lambda,sigma);
end
% budget 前两列和末两列均为面通量的时间积分，第 3 列为扩散造成的质量增量。
budget=zeros(n,5); net=0; maxRes=0; maxIt=0;
for k=1:M
    %% 对流第一阶段。Burgers 体积分 int_{-1}^1 f(q+b xi) dxi=q^2+b^2/3。
    b=limit_slope(q,b,fv,left,right,L,R,mL(:,k),mR(:,k));
    cfl=max(cfl,max(c.*(abs(q)+abs(b))));
    neighbor=q(right)-b(right);
    neighbor(R)=gR(:,k);
    f0=bg_flux(q+b,neighbor);
    in0=f0(left);
    in0(L)=bg_flux(gL(:,k),q(L)-b(L));
    x=q+c.*(in0-f0);
    y=b+3*c.*(q.^2+b.^2/3-in0-f0);
    y(fv)=0;

    %% DG 两阶段，任一侧为 FV 的面共用子步起点通量
    y=limit_slope(x,y,fv,left,right,L,R,mL(:,k+1),mR(:,k+1));
    cfl=max(cfl,max(c.*(abs(x)+abs(y))));
    assert(cfl<=.30+10*eps,'单元 %d 所在补丁的 CFL 为 %g，子步 %d/%d。',ids(1),cfl,k,M);
    neighbor=x(right)-y(right);
    neighbor(R)=gR(:,k+1);
    f1=f0;
    f1(stage2)=bg_flux(x(stage2)+y(stage2),neighbor(stage2));
    in1=f1(left);
    in1(L)=bg_flux(gL(:,k+1),x(L)-y(L));
    in1(leftFV)=in0(leftFV);
    incoming=.5*dt*(in0+in1);
    outgoing=.5*dt*(f0+f1);
    budget(:,1)=budget(:,1)+incoming;
    budget(:,2)=budget(:,2)+outgoing;
    net=net+sum(incoming(L))-sum(outgoing(R));
    b=.5*(b+y+3*c.*(x.^2+y.^2/3-in1-f1));
    q=q+(incoming-outgoing)./h;
    q(fv)=x(fv);
    b=limit_slope(q,b,fv,left,right,L,R,mL(:,k+1),mR(:,k+1));

    %% 联合后向 Euler 扩散，弱扩散下迭代至离散方程残差收敛
    gl=gL(:,k+1); gr=gR(:,k+1); it=1;
    if direct
        rhs=[h.*q;h.*b/3]+loadBC*[gl;gr];
        u=A\rhs;
        x=u(1:n); y=u(n+1:end);
    else
        x=q; y=b;
        for it=1:80
            [dq,db]=diffusion(x,y,h,dg,i,j,L,R,both,trans,sigma,gl,gr);
            qNew=q+lambda*dq./h;
            bNew=b+3*lambda*db./h;
            change=max(max(abs(qNew-x)),max(abs(bNew-y)));
            x=qNew; y=bNew;
            if it>=2 && change<=5e-16, break; end
        end
        assert(change<=5e-16,'单元 %d 扩散迭代未收敛，子步 %d，mu=%g。',ids(1),k,mu);
    end
    maxIt=max(maxIt,it);
    [dq,db,f,external]=diffusion(x,y,h,dg,i,j,L,R,both,trans,sigma,gl,gr);
    maxRes=max([maxRes,max(abs((x-q)-lambda*dq./h)),max(abs((y-b)-3*lambda*db./h))]);
    budget(:,3)=budget(:,3)+h.*(x-q);
    budget(i,4)=budget(i,4)+lambda*f;
    budget(j,5)=budget(j,5)+lambda*f;
    net=net+lambda*external;
    q=x; b=y;
end

b=limit_slope(q,b,fv,left,right,L,R,mL(:,end),mR(:,end));
end

%% 物理通量守恒。各单元用各自的弦长恢复质量，不直接比较均值增量。
patch=[q,b];
a=i(mixed); d=j(mixed);
faces=[reshape(ids(d),[],1),budget(a,2),budget(d,1),budget(a,4),budget(d,5)];
rowDefect=max(abs(q-q0+(-budget(:,1)+budget(:,2)-budget(:,3))./h));
balance=abs(sum(h.*(q-q0))-net);
assert(all(isfinite(patch),'all') && all(b(fv)==0),'单元 %d 所在补丁解无效。',ids(1));
assert(isequal(faces(:,2),faces(:,3)) && isequal(faces(:,4),faces(:,5)), ...
    '单元 %d 所在补丁的 DG/FV 面通量不一致。',ids(1));
assert(maxRes<2e-14*(1+mu) && rowDefect<2e-12 && balance<1e-12*(1+mu), ...
    '单元 %d，mu=%g，扩散残差 %g，逐格残差 %g，补丁收支 %g。',ids(1),mu,maxRes,rowDefect,balance);
info=struct('max_res',maxRes,'max_it',maxIt,'balance',balance,'row_defect',rowDefect, ...
    'faces',faces,'budget',budget,'cfl',cfl);
end

function b=limit_slope(q,b,fv,left,right,L,R,meanL,meanR)
ql=q(left); qr=q(right);
ql(L)=meanL; qr(R)=meanR;
a=.75*(q-ql); c=.75*(qr-q);
b=max(0,min(min(a,c),b))+min(0,max(max(a,c),b));
b(fv)=0;
end

function [dq,db,f,external]=diffusion(q,b,h,dg,i,j,L,R,both,trans,sigma,gl,gr)
% -K u 加边界载荷。f 沿弧长增加方向，fL 和 fR 均按外法向。
jump=(q(i)-q(j))+b(i)+b(j);
f=trans.*jump-both.*(b(i)./h(i)+b(j)./h(j));
dq=zeros(size(q));
dq(i)=-f; dq(j)=dq(j)+f;
db=-4*b./h;
db(i)=db(i)+both.*jump./h(i)-f;
db(j)=db(j)+both.*jump./h(j)-f;

jumpL=q(L)-gl-b(L);
jumpR=q(R)-gr+b(R);
fL=((2+(sigma-2)*dg(L)).*jumpL+2*b(L))./h(L);
fR=((2+(sigma-2)*dg(R)).*jumpR-2*b(R))./h(R);
dq(L)=dq(L)-fL; dq(R)=dq(R)-fR;
db(L)=db(L)-(2*jumpL./h(L)-fL);
db(R)=db(R)+(2*jumpR./h(R)-fR);
db(~dg)=0;
external=-sum(fL)-sum(fR);
end

function [factor,loadBC]=joint_diffusion(h,dg,i,j,L,R,both,trans,lambda,sigma)
% 质量矩阵 diag(h,h/3)，内面项 J' T J - J' D - D' J。
n=numel(dg); nf=numel(i); e=(1:nf)';
J=sparse([e;e;e;e],[i;j;n+i;n+j],[ones(nf,1);-ones(nf,1);double(dg(i));double(dg(j))],nf,2*n);
D=sparse([e;e],[n+i;n+j],[both./h(i);both./h(j)],nf,2*n);
K=spdiags([zeros(n,1);4*dg./h],0,2*n,2*n);
if nf>0
    K=K+J'*spdiags(trans,0,nf,nf)*J-J'*D-D'*J;
end
id=[L;R]; nb=numel(id);
if nb>0
    e=(1:nb)';
    s=[-ones(size(L));ones(size(R))].*dg(id);
    Jb=sparse([e;e],[id;n+id],[ones(nb,1);s],nb,2*n);
    Db=sparse(e,n+id,2*s./h(id),nb,2*n);
    Tb=spdiags((2+(sigma-2)*dg(id))./h(id),0,nb,nb);
    K=K+Jb'*Tb*Jb-Jb'*Db-Db'*Jb;
    loadBC=lambda*(Jb'*Tb-Db');
else
    loadBC=sparse(2*n,0);
end
% 非均匀 h 下的稀疏累加次序可能造成末位不对称，仅清除舍入量。
assert(norm(K-K',inf)<=1e-13*norm(K,inf),'扩散矩阵不对称。');
K=(K+K')/2;
mass=[h;h/3];
factor=decomposition(spdiags(mass,0,2*n,2*n)+lambda*K,'chol');
end
