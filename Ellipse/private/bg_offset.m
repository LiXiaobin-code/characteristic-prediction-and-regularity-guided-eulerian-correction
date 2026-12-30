function [t,n]=bg_offset(c,ids,ds)
% Intrinsic fractional offset ds (cell units) mapped to elliptical coordinates.
ang=ppval(c.geo.to_theta,2*pi*(c.s(ids)+c.h*ds)/c.L);
dx=(2*cos(ang)-c.X(ids,1))/c.h; dy=(sin(ang)-c.X(ids,2))/c.h;
t=dx.*c.tau(ids,1)+dy.*c.tau(ids,2);
n=dy.*c.tau(ids,1)-dx.*c.tau(ids,2);
end
