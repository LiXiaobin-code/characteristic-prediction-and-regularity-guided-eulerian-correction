function [state,bad]=dupin_support(m,owner,state)
% Reuse geometry only while this macro step removes strong triangles.
% cell_support can visit only centers inside the closed ball of radius
% 1.5*rad(i). A removed triangle outside that ball cannot alter the BFS.
assert(m.kind==3)
strong=owner==1;
clean=true(m.N,1); clean(m.t(~strong,:))=false;
if ~isempty(state) && nnz(state.strong & ~strong)<=256
    % Strong cells only leave the set. A new border cell must contain an
    % affected vertex in its 20-point stencil. The tree gives a superset.
    removed=find(state.strong & ~strong);
    affected=unique(m.t(removed,:));
    border=state.border(strong(state.border));
    if ~isempty(affected)
        hits=rangesearch(m.cellTree,m.p(affected,:),max(m.rad)+1e-10,'SortIndices',false);
        near=unique(reshape([hits{:}],[],1));
        near=near(strong(near));
        border=union(border,near(~all(reshape(clean(m.st(near,:)),numel(near),20),2)));
        border=border(:);
    end
    if m.checkFast
        assert(isequal(border,find(strong & ~all(clean(m.st),2))),'Changed border')
    end
else
    border=find(strong & ~all(clean(m.st),2));
end
width=zeros(numel(border),1);
support=m.st(border,:);
dirty=true(numel(border),1);
if ~isempty(state)
    assert(~any(strong & ~state.strong))
    removed=find(state.strong & ~strong);
    if numel(removed)<=48
        [seen,pos]=ismember(border,state.border);
        dirty=~seen;
        z=m.center(border,:); lim=(1.5*m.rad(border)).^2;
        for i=removed(:)'
            dirty=dirty | sum((z-m.center(i,:)).^2,2)<=lim;
        end
        support(~dirty,:)=state.support(pos(~dirty),:);
        width(~dirty)=state.width(pos(~dirty));
    end
end
I=find(dirty);
if ~isempty(I)
    if exist('support_batch','file')==3
        [J,k]=support_batch(m.p,m.t,m.center,m.nb,m.rad,strong,border(I));
        width(I)=k;
        for j=1:20
            active=k>=j;
            support(I(active),j)=J(active,j);
        end
    else
        for row=I(:)'
            J=cell_support(m,border(row),strong);
            width(row)=numel(J); support(row,1:width(row))=J;
        end
    end
end
bad=false(m.M,1); bad(border(width<10))=true;
state=struct('strong',strong,'border',border,'support',support,'width',width,'searched',numel(I));
end
