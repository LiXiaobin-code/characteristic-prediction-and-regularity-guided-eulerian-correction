function b=cap_velocity(X,delta)
% b = grad(Psi) cross N; prescribed, solenoidal and tangent to the equator.
n=X./[2 1.4 1.6].^2;
n=n./vecnorm(n,2,2);
[~,G]=cap_stream(X,delta);
b=cross(G,n,2);
end
