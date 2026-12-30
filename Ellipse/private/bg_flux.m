function f=bg_flux(l,r)
% Rusanov face flux for f(u)=u^2/2, oriented in increasing arclength.
f=(l.^2+r.^2)/4-.5*max(abs(l),abs(r)).*(r-l);
end
