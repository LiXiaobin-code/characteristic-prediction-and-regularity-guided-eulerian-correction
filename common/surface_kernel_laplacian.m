function rhs=surface_kernel_laplacian(d,n,H,nu)
r=vecnorm(d,2,2);
[~,g,F]=mat_kernel(r,nu,18);
dn=d*n'; frac=zeros(size(r));
J=r>0; frac(J)=max(0,1-(dn(J)./r(J)).^2);
rhs=g.*(2+H*dn)+F.*frac;
end
