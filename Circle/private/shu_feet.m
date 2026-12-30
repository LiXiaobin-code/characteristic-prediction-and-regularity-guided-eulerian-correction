function [rhs,widths,extrapolated,footStart]=shu_feet(old,cfg,targets,level)
% 核阶按降序存放。首行是 nu=4，K+1 和 K+2 分别为 P1-DG 和 FV。
orders=double(cfg.W.orders(:)); K=numel(orders);
assert(K>=1 && orders(1)==4 && all(diff(orders)<0),'Invalid descending Shu kernel library.')
if ~isfield(cfg,'nOrders'), cfg.nOrders=K; end
assert(cfg.nOrders==K,'Kernel count does not match cfg.W.orders.')
if nargin<3, targets=(1:cfg.N)'; end
targets=double(targets(:));
if nargin<4, level=ones(size(targets)); else, level=double(level); end
% 只限制旧层强区的脚点插值偏移。若中心 20 点覆盖旧弱单元，保留原同侧搜索。
% 修改局部结构副本，不改变保存的块、检测器或扩散行。
weak=old.owner(:)>K;
count=cumsum([0;weak([end-9:end 1:end 1:9])]);
free=(count(21:end)==count(1:end-20));
r=cfg.preferRadius;
old.blocks(free,2)=min(-10+r,max(-10-r,old.blocks(free,2)));
if cfg.fastFeet
    [rhs,widths,extrapolated,footStart]=feet20_mex(old,cfg,targets,level);
else
    [rhs,widths,extrapolated,footStart]=reference_feet(old,cfg,targets,level);
end
end
