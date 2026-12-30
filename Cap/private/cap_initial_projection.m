function q=cap_initial_projection(m)
% 新初值在每个三角形上独立做 P1 L2 投影。三个系数的均值供 P0-FV 使用。
[B,w]=triangle_rule;
values=zeros(m.M,numel(w));
for k=1:numel(w)
    X=B(k,1)*m.p(m.t(:,1),:)+B(k,2)*m.p(m.t(:,2),:)+B(k,3)*m.p(m.t(:,3),:);
    values(:,k)=surface_initial(surface_map(X,2),2);
end
q=values*(B.*w)*(12*eye(3)-3*ones(3));
assert(max(abs(mean(q,2)-values*w))<1e-12)
end
