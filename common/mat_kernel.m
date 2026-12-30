function [K,g,h]=mat_kernel(r,nu,alpha)
z=alpha*r; hit=z>0;
if isa(z,'mp'), K=mp(ones(size(z))); else, K=ones(size(z)); end
if isa(z,'mp')
    v=mp(num2str(nu,'%.12g'));
else
    v=nu;
end
C=2^(1-v)/gamma(v);
u=z(hit);
K(hit)=C*u.^v.*besselk(v,u);
if nargout>1
    g=ones(size(z),'like',z)*(-alpha^2/(2*(v-1)));
    h=zeros(size(z),'like',z);
    g(hit)=-alpha^2*C*u.^(v-1).*besselk(v-1,u);
    h(hit)=alpha^2*C*u.^v.*besselk(v-2,u);
end
end
