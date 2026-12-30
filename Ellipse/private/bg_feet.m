function [rhs,widths,extr,wn,orth,stage,ib,foot]=bg_feet(old,c,A)
% RK1: one explicit Euler backtrack, followed by closest-point projection.
% DG: centre value for k1 and old P1 traces at projected locations.
% FV: old cell mean. Every RBF evaluation here uses nu=4 on the old support.
q=old.values; k1=q.*c.tau;
[ib,d,t,n,~,ob]=bg_cp_stage(c.X-c.dt*k1,q,c);
[rhs,widths,extr,wb]=bg_old_value(old,c,A,ib,d,t,n);
% Save the exact projected point in its donor frame. Never retrace for a new order.
foot=struct('donor',ib,'d',d,'t',t,'n',n);
wn=wb; orth=ob;
% Keep the final foot in each third column. The two unused stage slots are zero.
stage=[0,0,nnz(widths==0),0,0,nnz(widths>0&widths<c.k),0,0,nnz(extr),0,0,wb,0,0,ob];
assert(isequal(widths==0,old.owner(ib)>c.K))
end
