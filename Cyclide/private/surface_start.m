function old=surface_start(m,dt)
old.u=surface_initial(m.p,m.kind); old.initial=true;
old.owner=ones(m.M,1); old.level=old.owner;
% 初值来自给定函数，尚未使用离散核。0 不是可选核阶。
old.order=zeros(m.N,1);
[old.raw,s]=surface_detect(m,old.u);
[old.owner,old.level]=surface_partition(m,s);
old.q=surface_p0(m.qInitial,old.owner);
old.node=surface_nodal(m,old.q);
support=[];
for j=1:64
    [support,bad]=dupin_support(m,old.owner,support);
    if ~any(bad), [old,bad]=surface_ready(m,old,dt,support); end
    if ~any(bad), return; end
    old.owner(bad)=4; old.level(bad)=1;
end
error('Initial support closure failed.')
end
