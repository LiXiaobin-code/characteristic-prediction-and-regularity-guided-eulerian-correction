function [work,balls]=surface_patch(m,old,core,raw0,raw,Rpatch,balls)
% Cover each chordal ball by intersecting triangle bounding balls.
% A shared face gets one outer cell layer and a two-time support check.
eligible=classify_s(raw0) & classify_s(raw) & all_strong_nodes(m,old.owner);
eligible(m.t(core,:))=false;
if nargin<7 || isempty(balls)
    work=core; id=find(core);
else
    assert(all(core(balls.core)))
    work=balls.cover | core; id=find(core & ~balls.core);
end
if ~any(core), balls=[];return; end
outerRadius=max(m.r);
for b=1:1024:numel(id)
    I=id(b:min(b+1023,numel(id)));
    [J,d]=rangesearch(m.cellTree,m.z(I,:),max(Rpatch(I))+outerRadius,'SortIndices',false);
    % With only one center left, repelem(scalar,n) returns a row.
    % Keep each distance paired with its own two radii, including that tail.
    cells=reshape([J{:}],[],1); dist=reshape([d{:}],[],1);
    radius=reshape(repelem(Rpatch(I),cellfun(@numel,J)),[],1);
    cellRadius=reshape(m.r(cells),[],1);
    assert(isequal(size(radius),size(dist),size(cells),size(cellRadius)))
    inside=dist<=radius+cellRadius;
    if numel(I)==1
        assert(isequal(inside,d{1}(:)<=Rpatch(I)+reshape(m.r(J{1}),[],1)))
    end
    work(cells(inside))=true;
end
% Only the union of the original balls is reused, never a previous closure.
balls=struct('core',core,'cover',work);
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
