function [old,bad]=surface_ready(m,old,dt,state)
% Validate each strong donor and compute the old traces for the next step.
% The projected P1 representation is used only in weak-region transfers.
if nargin<4
    [state,bad]=cap_support(m,old.owner,[]);
    if any(bad), return; end
end
assert(isequal(state.strong,old.owner==1) && all(state.width>=10))
bad=false(m.M,1);
foot=m.foot; face=m.face; bary=m.bary; factor=m.factor;
if isfield(m,'near'), near=m.near; else, near=knnsearch(m.tree,foot); end
strong=state.strong; border=state.border;
st=m.st; width=20*ones(m.M,1);
st(border,:)=state.support; width(border)=state.width;
% 仅保存边界附近实际变动的供值模板。重算时禁止重新追踪脚点。
old.departure=struct('foot',foot,'face',face,'donor',near,'bary',bary,'factor',factor,...
    'border',border,'support',st(border,:),'width',width(border));
ids=find(strong); old.proj=old.q;
[p,ok]=surface_values(m,ids,st,width,old.level,old.u,[]);
old.proj(ids,:)=p; bad(ids(~ok))=true;
sel=strong(face);
old.rhs=zeros(m.N,1);
old.rhs(~sel)=sum(old.q(face(~sel),:).*bary(~sel,:),2);
[v,ok]=surface_values(m,face(sel),st,width,ones(m.M,1),old.u,foot(sel,:),[],find(sel));
old.rhs(sel)=v;
old.rhs=factor.*old.rhs;
d=face(sel); bad(d(~ok))=true;
if old.initial, old.proj=old.q; end
end
