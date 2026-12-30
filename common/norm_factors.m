function [R,B,S]=norm_factors(P,alpha,nu)
n=size(P,1); R=zeros(n*(n+1)/2,numel(nu));
T=eye(n); T(2:end,1)=-1; pack=tril(true(n));
D=sqrt((P(:,1)-P(:,1)').^2+(P(:,2)-P(:,2)').^2+(P(:,3)-P(:,3)').^2);
B=zeros(1,2); S=B; large=[];
for j=1:numel(nu)
    K=mat_kernel(D,nu(j),alpha);
    [L,fail]=chol(K,'lower');
    if fail || min(diag(L))<2e-3
        if isempty(large)
            assert(~isempty(which('mp')),'Ill-conditioned native norm matrix needs Advanpix.')
            precision=mp.Digits; restore=onCleanup(@() mp.Digits(precision));
            mp.Digits(40); X=mp(P);
            large=sqrt((X(:,1)-X(:,1)').^2+(X(:,2)-X(:,2)').^2+(X(:,3)-X(:,3)').^2);
        end
        Q=mat_kernel(large,nu(j),mp(alpha));
        V=double(chol(Q,'lower')\mp([ones(n,1),T(:,2:end)]));
    else
        V=L\[ones(n,1),T(:,2:end)];
    end
    R(:,j)=V(pack);
    if j>numel(nu)-2
        a=j-numel(nu)+2;
        B(a)=log(norm(V(:,1)));
        S(a)=log(norm(V*T,2))-B(a);
    end
end
end
