function cfg = shu_tables(root,N,dt)
% 单位圆的回溯、谱参考和 4 至 20 点三次增广权重。全域采用同一角位移。
cfg.N=N; cfg.h=2*pi/N; cfg.chord=2*sin(cfg.h/2); cfg.dt=dt;
cfg.substeps=ceil(dt/(.30*cfg.chord));
foot=-atan(dt)/cfg.h;  % Euler backtracking followed by radial projection.
cfg.donor=round(foot);
cfg.fraction=foot-cfg.donor;
% Use the same rounded radius for center selection and foot interpolation.
cfg.W=load(fullfile(root,'tables','cubic.mat'));
cfg.nOrders=numel(cfg.W.orders);
cfg.spec=load(fullfile(root,'tables','spectrum.mat'));
M=load(fullfile(root,'tables','detector_geometry.mat'),'G');
cfg.idx=double(M.G.idx);
cfg.orig=double(M.G.offset(double(M.G.group(:)),1));
assert(cfg.W.N==N && M.G.N==N && cfg.W.k==20 && cfg.W.grid==12 ...
    && isequal(double(cfg.W.orders(:)),[4;3.5;3;2.5]) && cfg.W.kappaH==.05 ...
    && abs(foot-cfg.W.foot)<1e-12 && cfg.fraction<0 && cfg.substeps==112, ...
    '当前表格只适用于 N=20000、T=2*pi、600 个宏步的指定参数。');
[cfg.good,cfg.maxShift]=shu_admissible(cfg);
cfg.footRadius=cfg.maxShift;
% 序号为 (核阶索引,点数,目标在模板中的位置,取样位置)。
% 取样位置 3、4、6 分别表示四分点、真实 RK 脚点、单元面。
flat = @(U) reshape(permute(U,[5 1 2 3 4]),20,[]);
cfg.point=flat(cfg.W.point);
cfg.int0=flat(cfg.W.integral0);
cfg.int1=flat(cfg.W.integral1);
cfg.weightNorm=sum(abs(cfg.point),1);

% Detector matched chord curvature search and fine grids at nu = 1 and 2.
S=cfg.spec; k=20;
nu=S.mGrid(:)'-1; S.step=nu(2)-nu(1);
S.logShift=.5*((nu-1)*log(2)+gammaln(nu));
S.probeOrders=[1:5:31 33:41];
Q=permute(S.Qdet,[2 3 1]);
S.individual=Q(:,:,1:39);
S.probe=reshape(permute(Q(:,:,S.probeOrders),[1 3 2]),k*16,k);
S.ref=reshape(S.ref,1,[]); S.baseline=reshape(S.baseline,1,[]);
M=load(fullfile(root,'tables','fine.mat'));
assert(M.N==N && isequal(size(M.Q),[4*k k 1 2]));
assert(S.kappaH==M.kappaH && ismember(M.kappaH,(25:5:50)/1000) && S.N==N && S.k==20 && ...
    abs(S.kappa*cfg.chord-S.kappaH)<5e-16 && S.kappa==M.kappa)
S.fine=M.Q;
v=(1:2)'+(-2:2)/200;
S.fineShift=.5*((v-1)*log(2)+gammaln(v));
cfg.spec=S;
end
