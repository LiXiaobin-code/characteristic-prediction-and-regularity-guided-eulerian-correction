function [w,W,defect]=surface_weights(m,i,ids,nu)
if m.kind==2 && m.bd(i)
    % Dirichlet 边界的单位行。
    w=double(ids(:)==i); W=0; defect=0; assert(sum(w)==1)
    return
end
x=m.x(ids,:); n=m.n(i,:); d=x-m.x(i,:); r=vecnorm(d,2,2); h=max(r);
[P,e1,e2]=chart_basis(d,n,h);
w=[]; W=Inf; defect=Inf;
if rank(P)<10, return; end
D=sqrt((x(:,1)-x(:,1)').^2+(x(:,2)-x(:,2)').^2+(x(:,3)-x(:,3)').^2);
K=mat_kernel(D,nu,18);
dn=d*n'; rt2=max(0,r.^2-dn.^2);
b=zeros(10,1);
rhs=surface_kernel_laplacian(d,n,m.H(i),nu);
b([4 6])=2/h^2;
A=[K P;P' zeros(10)]; f=[rhs;b];
if rcond(A)<1e-16, return; end
v=A\f;
defect=norm(A*v-f,inf)/max(1,norm(f,inf));
w=v(1:numel(ids)); w(ids==i)=w(ids==i)-sum(w);
scale=min(r(r>0));
if ~isfinite(defect) || defect>1e-9 || norm(w,1)*scale^(2-m.bd(i))>=80 || norm(P'*w-b,inf)>1e-8*max(norm(b,inf),1)
    w=[]; return
end
W=sum(abs(w).*rt2.^2);
end
