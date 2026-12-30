function [patch,info] = shu_weak(old,history,work,owner,cfg)
%SHU_WEAK 在固定补丁上从旧层推进一个宏步，按 find(work) 的顺序返回 [q,b]。
%   u_i = q_i + b_i*xi，-1 <= xi <= 1。缓冲层用 DG，只有 owner=6 用 P0。
%   history.traces 和 history.means 的下标为 [全局单元, 左/右, 旧层/预测层]。
ids = find(work(:));
n = numel(ids);
N = numel(work);
patch = zeros(n,2);
info = struct('max_res',0,'max_it',0,'balance',0,'row_defect',0, ...
              'faces',zeros(0,5),'budget',zeros(n,5));
if n == 0
    return
end

%% 周期邻接和局部初值
h = cfg.chord;
M = cfg.substeps;
c = cfg.dt/(M*h);
mu = cfg.epsilon*cfg.dt/(M*h*h);
sigma = 4;
assert(c > 0 && c <= 0.30 && mu >= 0 && M == floor(M), ...
    'Invalid patch step at cell %d, CFL=%g, mu=%g.',ids(1),c,mu);
local = zeros(N,1);
local(ids) = 1:n;
left = local(mod(ids-2,N)+1);
right = local(mod(ids,N)+1);
L = find(left == 0);
R = find(right == 0);
i = find(right ~= 0);             % 内面左单元
j = right(i);                     % 内面右单元
left(L) = L;                      % 以下索引占位，面上的数值由外迹替代
right(R) = R;
dg = reshape(owner(ids) ~= 6,[],1);
fv = ~dg;
q = old.modes(ids,1);
b = old.modes(ids,2);
b(fv) = 0;
q0 = q;

%% 两个固定端点按子步时间插值
theta = (0:M)/M;
gL = (1-theta).*history.traces(ids(L),1,1) + theta.*history.traces(ids(L),1,2);
gR = (1-theta).*history.traces(ids(R),2,1) + theta.*history.traces(ids(R),2,2);
mL = (1-theta).*history.means(ids(L),1,1) + theta.*history.means(ids(L),1,2);
mR = (1-theta).*history.means(ids(R),2,1) + theta.*history.means(ids(R),2,2);
assert(all(isfinite([gL;gR;mL;mR]),'all'),'Nonfinite exterior data at patch starting near cell %d.',ids(1));

%% 内面系数与联合后向 Euler 矩阵
% DG-DG 用 SIPDG，DG-FV 跨半格，FV-FV 跨一格。
both = dg(i) & dg(j);
mixed = xor(dg(i),dg(j));
trans = ones(size(i));
trans(both) = sigma;
trans(mixed) = 2;
stage2 = dg & dg(right);         % DG 右出流边界也使用第二阶段的内部迹
leftFV = L(fv(L));
direct = mu >= 0.005;
if direct
    [A,loadBC] = joint_diffusion(dg,i,j,L,R,both,trans,mu,sigma);
end
if ~direct && cfg.fastWeak
    [q,b,budget,net,maxRes,maxIt]=weak20_mex(q,b,dg,left,right,stage2,gL,gR,mL,mR,c,mu,h,sigma,M);
else
budget = zeros(n,5);
net = 0;
maxRes = 0;
maxIt = 0;

for k = 1:M
    %% 对流第一阶段，速度为 1，Rusanov 通量等于上游迹
    b = limit_slope(q,b,fv,left,right,L,R,mL(:,k),mR(:,k));
    f0 = q+b;
    in0 = f0(left);
    in0(L) = gL(:,k);
    x = q+c*(in0-f0);
    y = b+3*c*(2*q-in0-f0);
    y(fv) = 0;

    %% DG 用 SSP-RK2，接触 FV 的面在两阶段共用子步起点的通量
    y = limit_slope(x,y,fv,left,right,L,R,mL(:,k+1),mR(:,k+1));
    f1 = f0;
    f1(stage2) = x(stage2)+y(stage2);
    in1 = f1(left);
    in1(L) = gL(:,k+1);
    in1(leftFV) = in0(leftFV);
    incoming = 0.5*c*(in0+in1);
    outgoing = 0.5*c*(f0+f1);
    budget(:,1) = budget(:,1)+incoming;
    budget(:,2) = budget(:,2)+outgoing;
    net = net+sum(incoming(L))-sum(outgoing(R));
    b = 0.5*(b+y+3*c*(2*x-in1-f1));
    q = q+(incoming-outgoing);
    q(fv) = x(fv);
    b = limit_slope(q,b,fv,left,right,L,R,mL(:,k+1),mR(:,k+1));

    %% DG 与 FV 的扩散自由度共同求解，边界取子步末时刻
    gl = gL(:,k+1);
    gr = gR(:,k+1);
    it = 1;
    if direct
        rhs = [q;b/3] + loadBC*[gl;gr];
        u = A\rhs;
        x = u(1:n);
        y = u(n+1:end);
    else
        x = q;
        y = b;
        for it = 1:80
            [dq,db] = diffusion(x,y,dg,i,j,L,R,both,trans,sigma,gl,gr);
            qNew = q+mu*dq;
            bNew = b+3*mu*db;
            change = max(max(abs(qNew-x)),max(abs(bNew-y)));
            x = qNew;
            y = bNew;
            if it >= 2 && change <= 5e-16
                break
            end
        end
        assert(change <= 5e-16,'Diffusion iteration failed at cell %d, substep %d, mu=%g.',ids(1),k,mu);
    end
    maxIt = max(maxIt,it);
    [dq,db,f,external] = diffusion(x,y,dg,i,j,L,R,both,trans,sigma,gl,gr);
    maxRes = max([maxRes,max(abs((x-q)-mu*dq)),max(abs((y-b)-3*mu*db))]);
    budget(:,3) = budget(:,3)+(x-q);
    budget(i,4) = budget(i,4)+mu*f;
    budget(j,5) = budget(j,5)+mu*f;
    net = net+mu*external;
    q = x;
    b = y;
end

%% 核验每个混合面两侧的累计通量以及补丁收支
b = limit_slope(q,b,fv,left,right,L,R,mL(:,end),mR(:,end));
end
patch = [q,b];
a = i(mixed);
d = j(mixed);
faces = [ids(d),budget(a,2),budget(d,1),budget(a,4),budget(d,5)];
rowDefect = max(abs(q-q0-budget(:,1)+budget(:,2)-budget(:,3)));
balance = h*abs(sum(q-q0)-net);
assert(all(isfinite(patch),'all') && all(b(fv)==0),'Invalid DG/FV data at patch starting near cell %d.',ids(1));
assert(isequal(faces(:,2),faces(:,3)) && isequal(faces(:,4),faces(:,5)), ...
    'Inconsistent DG/FV flux at patch starting near cell %d.',ids(1));
assert(maxRes < 2e-14*(1+mu) && rowDefect < 2e-12 && balance < 1e-12*(1+mu), ...
    'Patch at cell %d, mu=%g, residual=%g, row defect=%g, balance=%g.',ids(1),mu,maxRes,rowDefect,balance);
info = struct('max_res',maxRes,'max_it',maxIt,'balance',balance, ...
              'row_defect',rowDefect,'faces',faces,'budget',budget);
end

function b = limit_slope(q,b,fv,left,right,L,R,meanL,meanR)
ql = q(left);
qr = q(right);
ql(L) = meanL;
qr(R) = meanR;
a = 0.75*(q-ql);
c = 0.75*(qr-q);
b = max(0,min(min(a,c),b))+min(0,max(max(a,c),b));
b(fv) = 0;
end

function [dq,db,f,external] = diffusion(q,b,dg,i,j,L,R,both,trans,sigma,gl,gr)
% 无量纲 -K u 加边界载荷。f 沿编号增加方向，fL 和 fR 均按外法向。
jump = (q(i)-q(j))+b(i)+b(j);
f = trans.*jump-both.*(b(i)+b(j));
dq = zeros(size(q));
dq(i) = -f;
dq(j) = dq(j)+f;
db = -4*b;
moment = both.*jump-f;
db(j) = db(j)+moment;
db(i) = db(i)+moment;

jumpL = q(L)-gl-b(L);
jumpR = q(R)-gr+b(R);
fL = (2+(sigma-2)*dg(L)).*jumpL+2*b(L);
fR = (2+(sigma-2)*dg(R)).*jumpR-2*b(R);
dq(L) = dq(L)-fL;
dq(R) = dq(R)-fR;
db(L) = db(L)-(2*jumpL-fL);
db(R) = db(R)+(2*jumpR-fR);
db(~dg) = 0;
external = -sum(fL)-sum(fR);
end

function [factor,loadBC] = joint_diffusion(dg,i,j,L,R,both,trans,mu,sigma)
% 自由度 [q;b]，P0 斜率为独立零自由度。内面为 t J'J - J'D - D'J。
n = numel(dg);
nf = numel(i);
e = (1:nf)';
J = sparse([e;e;e;e],[i;j;n+i;n+j], ...
           [ones(nf,1);-ones(nf,1);double(dg(i));double(dg(j))],nf,2*n);
D = sparse([e;e],[n+i;n+j],double([both;both]),nf,2*n);
K = spdiags([zeros(n,1);4*dg],0,2*n,2*n) ...
    +J'*spdiags(trans,0,nf,nf)*J-J'*D-D'*J;

% 人工边界的单侧 SIPDG 迹及 Nitsche 载荷
id = [L;R];
nb = numel(id);
if nb > 0
    e = (1:nb)';
    s = [-ones(size(L));ones(size(R))].*dg(id);
    Jb = sparse([e;e],[id;n+id],[ones(nb,1);s],nb,2*n);
    Db = sparse(e,n+id,2*s,nb,2*n);
    Tb = spdiags(2+(sigma-2)*dg(id),0,nb,nb);
    K = K+Jb'*Tb*Jb-Jb'*Db-Db'*Jb;
    loadBC = mu*(Jb'*Tb-Db');
else
    loadBC = sparse(2*n,0);
end
mass = ones(2*n,1);
mass(n+find(dg)) = 1/3;
factor = decomposition(spdiags(mass,0,2*n,2*n)+mu*K,'chol');
end
