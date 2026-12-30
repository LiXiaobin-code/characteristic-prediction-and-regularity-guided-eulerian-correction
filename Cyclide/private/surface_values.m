function [values,valid,weights]=surface_values(m,cells,st,width,level,u,query,queryLevel,targets)
% query is empty for L2 projection, otherwise one foot per donor cell.
% 低阶重算由到达点逐行指定核阶。同一个供体三角形可供给不同核阶的到达点。
if nargin<8 || nargin==9, queryLevel=level(cells); end
assert(numel(queryLevel)==numel(cells))
project=isempty(query);
if project, cols=3; else, cols=1; end
N=numel(cells); values=zeros(N,cols); valid=false(N,1);
% 可选第三个输出只供固定 20 点模板的纯 RBF 分支复用。
if nargout>2
    assert(all(width(cells)==20))
    weights=zeros(20,1+5*project,N);
end
if N==0, return; end
r=[.445948490915965 .091576213509771];
B=[r(1)*ones(3)+(1-3*r(1))*eye(3);r(2)*ones(3)+(1-3*r(2))*eye(3)];
wt=repelem([.223381589678011;.109951743655322],3);
proj=(B.*(wt/sum(wt)))*(12*eye(3)-3*ones(3));
% 在原批次得到实际 Q 后，逐项查表。缓存仅含几何权重及其原始有效性判定。
% 不缓存解、迹或改动原 Newton 停止条件。每次都以当前 u 重做乘加。
if nargout<3 && m.kind==3 && isfield(m,'cacheCardinal') && m.cacheCardinal && (project||nargin==9)
    persistent cellsKey footKey projW footW projOK footOK geometry rawQ finalIt needed
    if isempty(geometry)||~isequal(geometry.x,m.x)||~isequal(geometry.center,m.center)||...
       ~isequal(geometry.tangent,m.tangent)||~isequal(geometry.transverse,m.transverse)||~isequal(geometry.rad,m.rad)
        geometry=struct('x',m.x,'center',m.center,'tangent',m.tangent,'transverse',m.transverse,'rad',m.rad);
        cellsKey=zeros(39,m.M);footKey=zeros(25,m.N);
        projW=zeros(20,6,m.M);footW=zeros(20,1,m.N);
        projOK=false(m.M,1);footOK=false(m.N,1);
        rawQ=zeros(18,m.M); finalIt=zeros(m.M,1,'uint8'); needed=false(m.M,1);
    end
    cacheOn=true;
else
    cacheOn=false;
end
hits=0;misses=0; savedMap=0;
for code=1:4
    take=find(queryLevel==code);
    if isempty(take), continue; end
    for k=unique(width(cells(take)))'
        if k<10, continue; end
        rows=take(width(cells(take))==k);
        for b=1:1024:numel(rows)
            I=rows(b:min(b+1023,numel(rows))); d=cells(I);
            J=st(d,1:k); U=reshape(u(J),[],k);
            flat=all(U==U(:,1),2) & k==20 & nargout<3 & (nargin<8 || nargin==9);
            values(I(flat),:)=repmat(U(flat,1),1,cols); valid(I(flat))=true;
            if all(flat), continue; end
            I=I(~flat); d=d(~flat); J=J(~flat,:); U=U(~flat,:);
            n=numel(I);
            if project
                Q=zeros(n,6,3);
                for ax=1:3
                    Q(:,:,ax)=reshape(m.p(m.t(d,:),ax),n,3)*B';
                end
                if cacheOn && k==20 && n==1024
                    % Exact batch stopping rule. All six points in each cell
                    % converged at the stored iteration. At least one cell
                    % must have failed every earlier convergence check.
                    input=reshape(Q,n,18)';
                    it=finalIt(d(1));
                    if it>0 && all(finalIt(d)==it) && any(needed(d)) && isequal(input,rawQ(:,d))
                        Q=reshape(cellsKey(22:39,d)',n,6,3);
                        savedMap=savedMap+n;
                    else
                        [Q,it,necessary]=quad_map(reshape(Q,[],3),n);
                        Q=reshape(Q,n,6,3);
                        rawQ(:,d)=input; finalIt(d)=it; needed(d)=necessary;
                    end
                    if m.checkFast
                        direct=surface_map(reshape(input',[],3),m.kind);
                        assert(isequal(direct,reshape(Q,[],3)),'Quadrature point mismatch')
                    end
                else
                    if cacheOn && k==20, finalIt(d)=0; end
                    Q=reshape(surface_map(reshape(Q,[],3),m.kind),n,6,3);
                end
            else
                Q=reshape(query(I,:),n,1,3);
            end
            if cacheOn && k==20
                if project
                    index=d;
                    key=[repmat(code,n,1) J reshape(Q,n,18)]';
                    hit=all(cellsKey(:,index)==key,1)';
                    W=projW(:,:,index);ok=projOK(index);
                else
                    index=targets(I);
                    key=[repmat(code,n,1) d J reshape(Q,n,3)]';
                    hit=all(footKey(:,index)==key,1)';
                    W=footW(:,:,index);ok=footOK(index);
                end
                hits=hits+nnz(hit);misses=misses+nnz(~hit);
                if any(~hit)
                    E=d(~hit); H=J(~hit,:);
                    X=reshape(m.x(H(:),:),numel(E),k,3);
                    [v,ok0]=cardinal(X,Q(~hit,:,:),m.center(E,:),m.tangent(E,:),m.transverse(E,:),m.rad(E),code,m.checkFast);
                    W(:,:,~hit)=v;ok(~hit)=ok0;
                    entry=index(~hit);
                    if project
                        cellsKey(:,entry)=key(:,~hit);projW(:,:,entry)=v;projOK(entry)=ok0;
                    else
                        footKey(:,entry)=key(:,~hit);footW(:,:,entry)=v;footOK(entry)=ok0;
                    end
                end
            else
                X=reshape(m.x(J(:),:),n,k,3);
                [W,ok]=cardinal(X,Q,m.center(d,:),m.tangent(d,:),m.transverse(d,:),m.rad(d),code);
            end
            if nargout>2, weights(:,:,I)=W; end
            out=U(:,1)+reshape(pagemtimes(reshape((U-U(:,1))',1,k,[]),W),size(Q,2),n)';
            if project, out=out*proj; end
            values(I,:)=out; valid(I)=ok & all(isfinite(out),2);
        end
    end
end
end

function [p,it,necessary]=quad_map(x,n)
% Same Newton operations as the cyclide branch of surface_map. Record
% whether the six points in a cell force every earlier continuation.
a=2; b=1.9; c=sqrt(a*a-b*b);
d=ones(size(x,1),1); u=sum(x.^2,2)+b^2;
necessary=true(n,1);
for it=1:12
    X=a*x(:,1)-c*d; Y=b*x(:,2); R=hypot(X,Y); C=X./R;
    rad=d-c*C;
    step=(u-d.^2-2*R)./(2*rad);
    if all(abs(step)<2e-14), break; end
    necessary=necessary & any(reshape(abs(step)>=2e-14,n,6),2);
    d=d+step;
end
assert(all(abs(step)<2e-14) && all(rad>0))
v=x-[a*C,b*Y./R,zeros(size(C))];
z=(d-1)./rad; p=x-z.*v;
end

function [W,ok]=cardinal(X,Q,z,e1,e2,h,code,verify)
if nargin<8, verify=false; end
persistent useMex useLapack useFused checkedFused
if isempty(useMex), useMex=true; useLapack=true; useFused=true; checkedFused=false(4,6); end
n=size(X,1); k=size(X,2); count=size(Q,2);
Y=cat(2,X,Q)-reshape(z,n,1,3);
x=sum(Y.*reshape(e1,n,1,3),3)./h;
y=sum(Y.*reshape(e2,n,1,3),3)./h;
P=permute(cat(3,ones(size(x)),x,y,x.^2,x.*y,y.^2,x.^3,x.^2.*y,x.*y.^2,y.^3),[2 3 1]);
Z=permute(cat(2,X,Q),[2 3 1]);
fast=k==20 && n>=64;
Wfast=[];
if fast && useFused
    [~,splineCoeffs]=chordal_matern(0,code);
    Wfast=cardinal_batch(Z,splineCoeffs,k,P);
    if ~isempty(Wfast) && checkedFused(code,count) && ~verify
        W=Wfast; ok=true(n,1); return
    end
end
K=[];
if fast && useMex
    [~,splineCoeffs]=chordal_matern(0,code);
    try
        K=cardinal_batch(Z,splineCoeffs,k);
    catch ME
        useMex=false; useLapack=false;
    end
end
if isempty(K) || verify
    D=zeros(k,k+count,n);
    for j=1:3
        D=D+(Z(1:k,j,:)-permute(Z(:,j,:),[2 1 3])).^2;
    end
    K0=chordal_matern(18*sqrt(D),code);
    if ~isempty(K) && ~isequal(K,K0)
        useMex=false;
    end
    K=K0;
end
V=P(1:k,:,:);
A=[K(:,1:k,:),V;pagetranspose(V),zeros(10,10,n)];
R=[K(:,k+1:end,:);pagetranspose(P(k+1:end,:,:))];
C=[];
if fast && useLapack
    try
        C=cardinal_batch(A,R);
    catch ME
        useLapack=false;
    end
end
if isempty(C) || verify
    C0=pagemldivide(A,R);
    if ~isempty(C) && ~isequal(C,C0)
        useLapack=false;
    end
    C=C0;
end
if verify && fast
    persistent reported
    if isempty(reported), reported=zeros(4,6); end
    if ~reported(code,count)
        fprintf('CARDINAL_CHECK code=%d nrhs=%d n=%d spline=%d lapack=%d\n',code,count,n,useMex,useLapack)
        reported(code,count)=1;
    end
end
W=C(1:k,:,:);
res=reshape(max(abs(pagemtimes(A,C)-R),[],[1 2]),[],1);
norm1=reshape(max(sum(abs(W),1),[],2),[],1);
ok=res<1e-8 & norm1<10;
if ~isempty(Wfast)
    if ~isequal(Wfast,W) || ~all(ok)
        fprintf('FUSED_DISABLED code=%d count=%d max=%.8g\n',code,count,max(abs(Wfast-W),[],'all'))
        useFused=false;
    elseif ~checkedFused(code,count)
        fprintf('FUSED_MATCH code=%d count=%d n=%d\n',code,count,n)
        checkedFused(code,count)=true;
    end
end
end

function [phi,A]=chordal_matern(x,code)
% Uniform cubic spline lookup used only for the interpolation kernels.
persistent coeff
if isempty(coeff)
    nu=[4 3 2 1.5]; z=(0:24576)/2048;
    coeff=cell(4,1);
    for j=1:4
        [v,g]=mat_kernel(z,nu(j),1);
        P=spline(z,[0 v z(end)*g(end)]);
        coeff{j}=P.coefs;
    end
end
A=coeff{code};
i=min(floor(x*2048)+1,size(A,1)); dx=x-(i-1)/2048;
phi=reshape(A(i,1),size(x));
for j=2:4, phi=phi.*dx+reshape(A(i,j),size(x)); end
if any(x>12,'all')
    nu=[4 3 2 1.5]; phi(x>12)=mat_kernel(x(x>12),nu(code),1);
end
end
