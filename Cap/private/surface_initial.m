function u=surface_initial(p,kind)
% Analytic on the cap. Exactly zero on z=0 with zero first derivative.
assert(kind==2)
[c,h]=pulse_definition();
r=p(:,3)/c(3);
psi=((p(:,1)-c(1)).^2+(p(:,3)-c(3)).^2)/h(1)^2+(p(:,2)/h(2)).^2;
u=r.^2.*exp(1-r.^2-psi);
end
