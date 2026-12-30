function [rhs,widths,extrapolated,footStart] = reference_feet(old,cfg,targets,level)
% 同一组 RK1 脚点，按 targets 顺序返回。level 是本次插值核序号。
% 旧 owner 只界定独立弱迹和同侧 RBF 支撑，不能覆盖本次选阶。
N=cfg.N; owner=old.owner; u=old.values; fraction=cfg.fraction;
K=numel(cfg.W.orders);
if nargin<3, targets=(1:N)'; end
targets=targets(:); n=numel(targets);
if nargin<4, level=ones(n,1); end
level=double(level);
assert(isequal(size(level),[n 1]) && all(ismember(level,1:K)))
P=cfg.point; l1=cfg.weightNorm; radius=cfg.footRadius;
assert(fraction<0 && fraction>=-.5,'本表的脚点位于供值单元左半格。');
d=abs(fraction);
widths=zeros(n,1); extrapolated=false(n,1);
donors=mod(targets-1+cfg.donor,N)+1;
rhs=nan(n,1);
footStart=nan(n,1);
code=owner(donors);
assert(all(ismember(code,1:K+2)))
dg=code==K+1; fv=code==K+2;
id=donors(dg);
rhs(dg)=old.modes(id,1)+2*old.modes(id,2)*fraction;
rhs(fv)=old.modes(donors(fv),1);
for j=1:n
    i=donors(j);
    if owner(i)>K, continue; end
    % 反射后候选模板 [a,a+k-1] 在原网格中按递减顺序排列。
    right=0; left=0;
    while left<19
        m=i+left+1; if m>N, m=m-N; end
        if owner(m)>K, break; end
        left=left+1;
    end
    while right<19
        m=i-right-1; if m<1, m=m+N; end
        if owner(m)>K, break; end
        right=right+1;
    end
    edge=right==0;
    pref=1-old.blocks(i,1)-old.blocks(i,2);
    chosen=false;
    for k=min(20,left+right+1):-1:4
        nominal=-floor((k-1)/2);
        low=max(max(-left,nominal-radius),double(~edge)-k+1);
        high=min(min(0,right-k+1),nominal+radius);
        if low>high, continue; end
        preferred=nominal;
        if k==20, preferred=pref; end
        preferred=min(high,max(low,preferred));
        for delta=0:high-low
            for sign=[-1 1]
                a=preferred+sign*delta;
                if a<low || a>high || abs(a-nominal)>radius || abs(a+.5*(k-1)-d)>radius
                    continue
                end
                if edge
                    if a+k-1~=0 || d>.5, continue; end
                elseif d<a || d>a+k-1
                    continue
                end
                % 20 点权重展平后，核阶最快变化。RK1 脚点在第 5 个位置。
                col=level(j)+K*((k-1)-20*a+20*20*4);
                if l1(col)>0 && l1(col)<10
                    chosen=true; break
                end
            end
            if chosen, break; end
        end
        if chosen, break; end
    end
    if ~chosen
        error('N=%d，目标 %d 的供值单元 %d 在核序号 %d 上没有合格同侧模板。',N,targets(j),i,level(j));
    end
    val=0;
    for t=0:k-1
        m=i-(a+t);
        if m<1, m=m+N; elseif m>N, m=m-N; end
        val=val+P(t+1,col)*(u(m)-u(i));
    end
    rhs(j)=u(i)+val;
    widths(j)=k; footStart(j)=1-k-a;
    extrapolated(j)=(a+k-1==0);
end
assert(all(isfinite(rhs)),'脚点有非有限值。');
end
