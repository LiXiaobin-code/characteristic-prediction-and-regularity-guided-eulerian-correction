function [good,maxShift] = shu_admissible(cfg)
% 给定单位圆预计算表，检查 Matérn 核及背景行的支撑和权重。
% good(level,j) 表示目标点是 20 点模板第 j 点时，该阶行可用。
h = cfg.h;
W = cfg.W;
S = cfg.spec;
N = double(S.N);
assert(abs(N*h-2*pi)<1e-13 && double(W.N)==N && S.k==20 && W.k==20, ...
    'N=%d，核表与单位圆网格不一致。',N);
assert(isequal(double(W.orders(:)),[4;3.5;3;2.5]) && W.grid==12 && W.kappaH==0.05, ...
    'N=%d，插值表的核阶、积分网格或形状参数不一致。',N);
if isfield(cfg,'idx') && isfield(cfg,'orig')
    orig = double(cfg.orig(:));
    idx = mod((0:N-1)'+orig+(0:19),N)+1;
    assert(isequal(unique(orig),[-10;-9]) && isequal(double(cfg.idx),idx), ...
        'N=%d，原始 20 点模板的节点序号与首偏移不一致。',N);
end

%% 从实际预计算因子恢复 K，与归一化 Matérn 核逐阶核对。
nu = S.mGrid(:)-1;
assert(numel(nu)==41 && max(abs(nu-(1:41)'/10))<1e-14 && ...
    S.ref(end)>S.ref(end-1) && all(S.Qdet(:,1,1)==1), ...
    'N=%d，正则性核阶网格、归一化或尾端谱参考异常。',N);
T = eye(20);
T(2:end,1) = -1;
z = S.kappaH*sin((1:19)*h/2)/sin(h/2);
for j = 1:numel(nu)
    v = nu(j);
    phi = 2^(1-v)/gamma(v)*z.^v.*besselk(v,z);
    Q = reshape(S.Qdet(j,:,:),20,20);
    L = (Q*T)\eye(20);
    err = max(abs(L*L.'-toeplitz([1,phi])),[],'all');
    assert(err<5e-10,'N=%d，nu=%.1f 的核表误差为 %.4g。',N,v,err);
end

%% Shift radius in cells
radius = 2*sin((double(W.k)/2)*h/2);
arcCells = 2*asin((3/4)*radius/2)/h;
maxShift = ceil(arcCells);
j = 0:19;
interior = sin(h*min(j,19-j))>=4*sin(h/2);
lapNorm = sum(abs(W.lap),3);
% point 为 4×20×20×7×20，取宽度 20，检查两个方向的全部取值位置。
pointNorm = reshape(max(sum(abs(W.point(:,20,:,:,:)),5),[],4),4,20);
both = max(pointNorm,fliplr(pointNorm));
good = interior & lapNorm<80 & both<10 & isfinite(lapNorm+both);
assert(all(good(:,10:11),'all'),'N=%d，原始 RBF 行未通过权重检查。',N);
end
