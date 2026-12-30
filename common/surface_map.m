function [p,n,H,He,G]=surface_map(x,kind)
if kind==2
    invA=1./[2 1.4 1.6].^2;
    r=sqrt(sum(x.^2.*invA,2)); p=x./r;
    if nargout==1, return; end
    z=p.*invA; nz=vecnorm(z,2,2); n=z./nz;
    H=(sum(invA)-sum(n.^2.*invA,2))./nz;
    % 基础场 e_y cross n 的势为 -y。系数 g 在求积点另乘。
    He=-p(:,2);
    if nargout>4, G=([0 -1 0]+p(:,2).*z)./r; end
else
    a=2; b=1.9; c=sqrt(a*a-b*b);
    d=ones(size(x,1),1); u=sum(x.^2,2)+b^2;
    for it=1:12
        X=a*x(:,1)-c*d; Y=b*x(:,2); R=hypot(X,Y); C=X./R;
        rad=d-c*C;
        step=(u-d.^2-2*R)./(2*rad);
        if all(abs(step)<2e-14), break; end
        d=d+step;
    end
    assert(all(abs(step)<2e-14) && all(rad>0),'Cyclide projection left the regular tube.')
    v=x-[a*C,b*Y./R,zeros(size(C))];
    z=(d-1)./rad; p=x-z.*v;
    if nargout==1, return; end
    s=sum(p.^2,2)+b^2-1;
    grad=s.*p-2*[a*(a*p(:,1)-c),b^2*p(:,2),zeros(size(s))];
    scale=vecnorm(grad,2,2); n=grad./scale;
    H=(2*s+2*(sum(p.^2,2)-sum(n.*p,2).^2)-2*(a^2*(1-n(:,1).^2)+b^2*(1-n(:,2).^2)))./scale;
    He=p(:,1)-p(:,2);
    if nargout>4
        dx=v./rad;
        dX=[a 0 0]-c*dx;
        dY=repmat([0 b 0],numel(C),1);
        sn=Y./R;
        rot=(sn.*dX-C.*dY)./R;
        dC=sn.*rot; dS=-C.*rot;
        dz=(dx-z.*(dx-c*dC))./rad;
        G=(1-z).*[1 -1 0]-(v(:,1)-v(:,2)).*dz+z.*(a*dC-b*dS);
    end
end
end
