function [level,inherit,reselect,recompute,unresolved]=dual_order(sdep,sstar,depLevel,strong,nuLib,D,delta_s,delta0,usable)
% 核阶序号按 nu 从大到小排列。0 表示旧供体是弱单元，没有可继承的核。
% 未重选与不需要重算是两个独立事件。仅对 strong 行返回有效核阶。
N=numel(strong); nuLib=double(nuLib(:)'); K=numel(nuLib);
assert(isequal(size(sdep),[N 1]) && isequal(size(sstar),[N 1]) && isequal(size(depLevel),[N 1]))
assert(isequal(size(usable),[N K]) && all(diff(nuLib)<0) && all(nuLib>0))
assert(ismember(D,[2 3]) && isscalar(delta_s) && delta_s>0 && isscalar(delta0) && delta0>0)
strong=logical(strong(:)); usable=logical(usable);
assert(all(depLevel>=0 & depLevel<=K & depLevel==fix(depLevel)))
prior=max(double(depLevel),1);
feasible=usable((1:N)'+N*(prior-1));
assert(all(any(usable(strong,:),2)),'No admissible order on a strong row. Check the original support closure.')
unresolved=strong & (~isfinite(sdep) | ~isfinite(sstar));
changed=strong & ~unresolved & abs(sdep-sstar)>delta_s;
invalid=strong & ~feasible;
reselect=changed | invalid;
inherit=strong & depLevel>0 & ~reselect;
level=ones(N,1);
level(strong)=prior(strong);
J=find(reselect);
if ~isempty(J)
    % (2.17) m_target=s_star+1/2+delta0，m=nu+D/2。
    target=sstar(J)+.5+delta0-D/2;
    assert(all(isfinite(target)),'Unavailable donor order with unresolved target regularity.')
    distance=abs(target-nuLib);
    distance(~usable(J,:))=Inf;
    % 原来的等距规则优先保留与供体阶更近的可用项。
    tied=distance<=min(distance,[],2)+8*eps(max(1,abs(target)));
    cost=abs(prior(J)-(1:K)); cost(~tied)=Inf;
    [~,level(J)]=min(cost,[],2);
end
recompute=strong & level~=1;
assert(all(level(inherit)==depLevel(inherit)) && ~any(inherit & reselect))
assert(all(usable(find(strong)+N*(level(strong)-1))))
end
