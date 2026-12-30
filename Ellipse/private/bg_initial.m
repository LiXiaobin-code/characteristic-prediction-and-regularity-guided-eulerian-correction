function modes=bg_initial(c,ids)
% L2 projection against 1 and xi on each uniform arclength cell.
j=(1:11)'; off=j./sqrt(4*j.^2-1);
[V,D]=eig(diag(off,1)+diag(off,-1)); xi=diag(D); w=V(1,:)'.^2;
s=c.s(ids)+.5*c.h*xi';
U=1+.3*sin(ppval(c.geo.to_theta,2*pi*s/c.L));
modes=[U*w,3*(U*(w.*xi))];
end
