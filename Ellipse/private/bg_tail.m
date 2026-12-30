function [v,d1,d2]=bg_tail(r2,nu)
% Matérn series after exact separation of all powers (r^2)^j with j<nu.
% z = alpha*distance, y = z^2/4 = delta*r2. Tail scaled to O(1) at r=8h.
persistent coeff half5 half7
if isempty(coeff)
    coeff=cell(4,1);
    for n=2:4
        H=[0,cumsum(1./(1:20))];
        j=0:10;
        a=factorial(n)./(factorial(j).*factorial(j+n));
        coeff{n}=[a; a.*(H(j+1)+H(j+n+1)-2*.57721566490153286)];
    end
    % x=r/8, z=0.4*x.  For nu=5/2 the normalized kernel is
    % exp(-z)*(1+z+z^2/3), for nu=7/2 it is exp(-z)*(1+z+2*z^2/5+z^3/15).
    % Strip the analytic terms before evaluation.  Divide the remaining
    % series by its leading coefficient in x, as in bg_features.
    j=5:30;
    half5=(-.4).^(j-5).*(j-1).*(j-3).*(15./factorial(j));
    j=7:30;
    half7=(-.4).^(j-7).*(j-1).*(j-3).*(j-5).*(105./factorial(j));
end
if nu==2.5 || nu==3.5
    if nu==2.5, c=half5; else, c=half7; end
    u=r2/64; x=sqrt(u);
    a=c(end);
    for j=numel(c)-1:-1:1
        a=a.*x+c(j);
    end
    v=u.^nu.*a;
    if nargout>1
        % Each full term is u^p with p=nu+(j-1)/2. At coincidence both
        % derivatives vanish because nu>2.
        d1=0; d2=0;
        for j=numel(c):-1:1
            p=nu+(j-1)/2;
            d1=d1.*x+p*c(j);
            d2=d2.*x+p*(p-1)*c(j);
        end
        d1=u.^(nu-1).*d1/64; d2=u.^(nu-2).*d2/4096;
    end
    return
end
C=coeff{nu}; y=(.025^2)*r2; ell=log(max(y,realmin));
a=C(1,end); b=C(2,end);
for j=size(C,2)-1:-1:1
    a=a.*y+C(1,j); b=b.*y+C(2,j);
end
u=r2/64;
v=(u.^nu).*(b-ell.*a);
if nargout>1
    % Derivatives with respect to the squared dimensionless chord.
    d1=zeros(size(u)); d2=d1;
    for j=size(C,2):-1:1
        p=nu+j-1; z=C(2,j)-ell.*C(1,j);
        d1=d1.*y+(p*z-C(1,j));
        d2=d2.*y+(p*(p-1)*z-(2*p-1)*C(1,j));
    end
    d1=u.^(nu-1).*d1/64; d2=u.^(nu-2).*d2/4096;
    d2(r2==0)=0;
end
end
