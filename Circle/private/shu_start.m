function [old,raw] = shu_start(cfg)
% 直接在圆周节点上采样初值。第一次回溯之前，用同样的检测器确定供值表示。
theta=((0:cfg.N-1)'+.5)*cfg.h;
u0=shu_profile(theta);
raw=shu_detect(u0,cfg);
[~,starts,shift,owner]=shu_choose(raw,cfg);
weak=owner>=5;
% 只有弱区需要积分初值。DG 保留两个自由度，FV 仅保留均值。
modes=shu_initial(cfg.N,false,weak);
modes(owner==6,2)=0;
u=u0;
u(weak)=modes(weak,1);
% RBF 单元没有模态，只有进入局部弱求解时才按需投影。
modes(~weak,:)=NaN;
old=struct('values',u,'owner',owner,'modes',modes, ...
           'blocks',shu_blocks(owner,starts,shift));
end
