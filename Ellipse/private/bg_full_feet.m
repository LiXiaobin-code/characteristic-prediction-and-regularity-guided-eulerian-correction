function [rhs,norm1,ok]=bg_full_feet(q,c,R,donor,t,n,a)
if nargin<7, a=-9-double(R.t(11,1,1)==0); end
assert(c.k==20 && numel(q)==c.N)
[rhs,norm1,ok]=ellipse_foot_mex(q,R,donor,t,n,a);
if nargout<3, assert(all(ok),'Unusable centred Burgers foot weights.');end
end
