function [x,res]=surface_solve(A,b,x)
if isempty(b), res=0; return; end
if numel(b)<60000
    x=A\b;
else
    diagA=diag(A); assert(all(diagA~=0));
    tol=5e-14;
    [x,flag]=gmres(A,b,20,tol,60,spdiags(diagA,0,numel(b),numel(b)),[],x);
    assert(flag==0 || norm(A*x-b,inf)<2e-10*(1+norm(b,inf)),'Implicit solve did not converge.')
end
res=norm(A*x-b,inf);
assert(isfinite(res) && res<2e-9*(1+norm(b,inf)),'Implicit residual too large.')
end
