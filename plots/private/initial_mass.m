function M = initial_mass
% Integrate the three patches on the smooth cyclide in the reference coordinates.
a=2; b=1.9; c=sqrt(a^2-b^2); d=1;
bands=[0 .04; .65 .85; 1.15 1.35];
j=(1:63)'; off=j./sqrt(4*j.^2-1);
[V,D]=eig(diag(off,1)+diag(off,-1));
x=diag(D); w=2*V(1,:).^2;
M=0;
for k=1:size(bands,1)
    lo=bands(k,1); hi=bands(k,2);
    theta=pi*((hi-lo)*x'+hi+lo)/2;
    phi=pi*(1+.1*x);
    J=b^2*(a-d*cos(phi)).*(d-c*cos(theta))./(a-c*cos(phi).*cos(theta)).^2;
    M=M+.05*pi^2*(hi-lo)*(w*J*w');
end
end
