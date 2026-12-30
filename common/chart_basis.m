function [P,e1,e2]=chart_basis(X,n,h)
[~,j]=min(abs(n)); I=eye(3);
e1=cross(n,I(j,:)); e1=e1/norm(e1); e2=cross(n,e1);
x=(X*e1')/h; y=(X*e2')/h;
P=[ones(size(x)),x,y,x.^2,x.*y,y.^2,x.^3,x.^2.*y,x.*y.^2,y.^3];
end
