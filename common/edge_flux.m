function f=edge_flux(l,r,beta,kind)
if kind==2
    f=max(beta,0).*l+min(beta,0).*r;
else
    F=@(u) 4*u.^2./(4*u.^2+(1-u).^2);
    d=@(u) abs(8*u.*(1-u)./(5*u.^2-2*u+1).^2);
    alpha=max(d(l),d(r));
    persistent critical
    if isempty(critical), critical=sort(real(roots([10 -15 0 1])))'; end
    for a=critical
        I=min(l,r)<=a & max(l,r)>=a;
        alpha(I)=max(alpha(I),d(a));
    end
    f=(beta.*(F(l)+F(r))-abs(beta).*alpha.*(r-l))/2;
end
end
