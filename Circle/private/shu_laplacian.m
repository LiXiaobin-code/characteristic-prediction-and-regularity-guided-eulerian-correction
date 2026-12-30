function Lh = shu_laplacian(starts,level,cfg,I)
% 第 i 行的 20 个节点从 i+starts(i) 开始，周期展开。权重表存放 h^2 L_h。
N=cfg.N;
if nargin<4, I=(1:N)'; end
I=I(:);  % 局部重算只装配 I 内的行，保留全部列以传入外部预测值。
J=mod(I-1+starts(I)+(0:19),N)+1;
row=level(I)-4*starts(I);
assert(all(cfg.good(row)),'RBF-FD 行未通过权重或支撑检查。');
lap=reshape(cfg.W.lap,80,20);
Lh=sparse(repmat(I,20,1),J(:),reshape(lap(row,:),[],1),N,N)/cfg.h^2;
end
