function [B,C]=bg_features(t,n,f,g,nu)
% The ellipse in the local tangent/inward-normal frame satisfies
% n=f*t^2+g*t*n+c*n^2. Remove pure cubic modes from each factor.
% Subtracting P*D'+D*P' from an augmented RBF kernel leaves all weights unchanged.
% The discarded analytic powers are j=0,...,ceil(nu)-1, including
% j=2 for nu=5/2 and j=3 for nu=7/2. Their non-cubic parts remain here.
R=t.^2+n.^2;
B=cat(2,n-f.*t.^2-f.*g.*t.^3,n.^2,t.*(n-f.*t.^2),R.*n);
if nu>3
    B=cat(2,B,t.*n.^2,R.^2,R.^2.*n,R.*t.*n,R.*n.^2,n.*t.^2,n.^3);
end
if nargout==1, return; end
% Multinomial coefficients of (R_x+R_y-2t_x t_y-2n_x n_y)^j.
delta=.025^2;
if nu==2.5
    scale=-.4^5/45;
elseif nu==3.5
    scale=.4^7/1575;
else
    scale=(-1)^nu*(64*delta)^nu/(factorial(nu-1)*factorial(nu));
end
c1=-delta/(nu-1)/scale;
C=zeros(size(B,2)); C(1,1)=-2*c1;
c2=-delta*c1/(2*(nu-2));
C(2,2)=6*c2; C(3,3)=8*c2; C(1,4)=-4*c2; C(4,1)=-4*c2;
if nu>3
    c3=-delta*c2/(3*(nu-3));
    J=zeros(size(C)); J(6,2)=3; J(7,1)=-6; J(8,3)=24; J(9,2)=12;
    D=zeros(1,11); D([5 4 10 11])=[-36 -12 -24 -8];
    C=C+c3*(J+J'+diag(D));
end
end
