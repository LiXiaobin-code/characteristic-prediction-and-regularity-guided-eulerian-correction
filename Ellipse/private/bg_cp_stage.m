function [donor,d,t,n,tau,orth]=bg_cp_stage(Z,q,c)
% Orthogonal projection at the supplied stage point. Input q is only used for ties.
% Closest point of a general stage position Z, then direct RBF interpolation of q.
x=Z(:,1); y=Z(:,2);
a=c.theta+sum((Z-c.X).*c.tau,2)./hypot(2*sin(c.theta),cos(c.theta));
for pass=1:3
    S=sin(a); C=cos(a); F=(2*x-3*C).*S-y.*C;
    a=a-F./(2*x.*C+y.*S-3*(C.^2-S.^2));
end
S=sin(a); C=cos(a);
orth=max(abs((2*x-3*C).*S-y.*C));
assert(orth<2e-13 && all(abs(a-c.theta)<0.1),'Closest-point projection failed.')
tau=[-2*S,C]./hypot(2*S,C);
r=ppval(c.geo.to_phase,mod(a,2*pi))*(c.N/(2*pi))+.5;
i=round(r); tie=abs(r-i+.5)<1e-10;
i(tie & q>0)=i(tie & q>0)-1;
d=r-i; d(tie)=sign(d(tie))*.5;
donor=1+mod(i-1,c.N);
dx=(2*C-c.X(donor,1))/c.h; dy=(S-c.X(donor,2))/c.h;
t=dx.*c.tau(donor,1)+dy.*c.tau(donor,2);
n=dy.*c.tau(donor,1)-dx.*c.tau(donor,2);
assert(all(abs(d)<=.5+1e-12) && all(abs(d-t)<2e-6))
end
