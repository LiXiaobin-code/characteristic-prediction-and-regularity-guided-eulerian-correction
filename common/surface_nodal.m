function u=surface_nodal(m,q)
u=accumarray(m.t(:),reshape(q.*m.area,[],1),[m.N 1])./m.nodeArea;
% 检测及节点外迹使用给定边值。DG 独立迹与 FV 均值留在 q 中。
if m.kind==2, u(m.bd)=0; end
end
