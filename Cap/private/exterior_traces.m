function [work,ext0,ext1]=exterior_traces(m,old,core,rawOld,raw,pred,work)
% Enlarge the patch until both time levels have admissible exterior data.
ext0=mean(old.proj,2); ext1=zeros(m.M,1);
while true
    outer=unique(m.nb(work,:)); outer(outer==0)=[];
    outer=outer(~work(outer));
    if isempty(outer), break; end
    widths=20*ones(m.M,1);
    [v0,ok0]=surface_values(m,outer,m.st,widths,old.level,old.u,[]);
    [v1,ok1]=surface_values(m,outer,m.st,widths,ones(m.M,1),pred,[]);
    valid=ok0 & ok1;
    if all(valid)
        ext0(outer)=mean(v0,2); ext1(outer)=mean(v1,2);
        break
    end
    work(outer(~valid))=true;
    validNode=(rawOld>=m.supportMin) & (raw>=m.supportMin) & all_strong_nodes(m,old.owner);
    validNode(m.t(core,:))=false;
    while true
        adjacent=unique(m.nb(work,:)); adjacent(adjacent==0)=[];
        adjacent=adjacent(~work(adjacent));
        more=adjacent(~all(reshape(validNode(m.st(adjacent,:)),numel(adjacent),20),2));
        if isempty(more), break; end
        work(more)=true;
    end
end
end
