function work=surface_patch(m,old,core,raw0,raw,Rpatch)
% Cover each chordal ball by intersecting triangle bounding balls.
% A shared face gets one outer cell layer and a two-time support check.
eligible=(raw0>=m.supportMin) & (raw>=m.supportMin) & all_strong_nodes(m,old.owner);
eligible(m.t(core,:))=false;
work=core;
if ~any(core), return; end
id=find(core); outerRadius=max(m.r);
for b=1:1024:numel(id)
    I=id(b:min(b+1023,numel(id)));
    [J,d]=rangesearch(m.cellTree,m.z(I,:),max(Rpatch(I))+outerRadius,'SortIndices',false);
    cells=[J{:}]'; dist=[d{:}]';
    radius=repelem(Rpatch(I),cellfun(@numel,J));
    % A single remaining center gives a row from repelem, distances are columns.
    work(cells(dist(:)<=radius(:)+m.r(cells(:))))=true;
end
outer=m.nb(work,:); work(outer(outer>0))=true;
while true
    outside=unique(m.nb(work,:)); outside(outside==0)=[];
    outside=outside(~work(outside));
    bad=outside(~all(reshape(eligible(m.st(outside,:)),numel(outside),20),2));
    if isempty(bad), break; end
    work(bad)=true;
end
assert(all(work(core)))
end
