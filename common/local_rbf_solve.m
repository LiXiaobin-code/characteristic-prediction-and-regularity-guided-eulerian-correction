function [back,res]=local_rbf_solve(pred,rhs,L,active,epsilon,dt)
% (2.18) 只组装非参考阶行。外部耦合点取全局预测，固定物理边界不作局部未知量。
% L 可以给出全部行，也可只给出与 find(active) 顺序一致的行。
N=numel(pred); assert(isequal(size(pred),size(rhs),size(active)) && iscolumn(pred))
active=logical(active); J=find(active); n=numel(J);
back=pred; res=0;
if n==0, return; end
if epsilon==0
    back(J)=rhs(J);
else
    assert(epsilon>0 && dt>0)
    if size(L,1)==N, L=L(J,:); end
    assert(isequal(size(L),[n N]) && issparse(L))
    A=speye(n)-(epsilon*dt)*L(:,J);
    b=rhs(J)+(epsilon*dt)*(L(:,~active)*pred(~active));
    if n<60000
        back(J)=A\b;
    else
        % 延用曲面大系统的 GMRES 参数和对角预条件。
        diagA=diag(A); assert(all(diagA~=0))
        [z,flag]=gmres(A,b,20,5e-14,60,spdiags(diagA,0,n,n),[],pred(J));
        assert(flag==0 || norm(A*z-b,inf)<2e-10*(1+norm(b,inf)))
        back(J)=z;
    end
    res=norm(back(J)-epsilon*dt*(L*back)-rhs(J),inf);
end
assert(all(isfinite(back)) && isequal(back(~active),pred(~active)))
end
