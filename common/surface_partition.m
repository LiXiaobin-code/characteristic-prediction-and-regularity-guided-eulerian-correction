function [owner,level]=surface_partition(m,s)
% RBF orders 4,3,2,1.5, then P1-DG and FV. Weaker vertices take priority.
score=min(reshape(s(m.t),size(m.t)),[],2);
level=ones(m.M,1);
level(score<5)=2; level(score<4)=3; level(score<3)=4;
[rbf,dg,fv]=classify_s(score);
owner=ones(m.M,1);
owner(dg)=4; owner(fv)=5;
level(~rbf)=1;
end
