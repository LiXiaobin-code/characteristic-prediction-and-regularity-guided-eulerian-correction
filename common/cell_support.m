function J=cell_support(m,i,strong)
% Breadth-first traversal restricted to the same connected strong side.
z=m.center(i,:); limit=(1.5*m.rad(i))^2;
known=i; frontier=i;
while ~isempty(frontier)
    nb=unique(m.nb(frontier,:)); nb=nb(nb>0); nb=nb(:);
    J=nb(strong(nb) & ~ismember(nb,known));
    frontier=J(sum((m.center(J,:)-z).^2,2)<=limit);
    known=[known(:);frontier(:)];
end
nodes=unique(m.t(known,:)); nodes=nodes(:);
d2=sum((m.p(nodes,:)-z).^2,2);
[d2,r]=sort(d2);
J=nodes(r(d2<=limit)); J=J(1:min(20,end));
while numel(J)>=10 && norm(mean(m.p(J,:),1)-z)>.5*m.rad(i)
    J(end)=[];
end
end
