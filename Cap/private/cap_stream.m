function [psi,G]=cap_stream(X,delta)
% Analytic stream function and its ambient gradient on the ellipsoidal cap.
y=X(:,2); z=X(:,3); d2=delta^2; R=sqrt(y.^2+z.^2+d2);
psi=2*y.*z./R;
if nargout>1
    G=2*[zeros(size(y)),z.*(z.^2+d2),y.*(y.^2+d2)]./R.^3;
end
end
