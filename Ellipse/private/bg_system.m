function R=bg_system(c,ids,a,k,nu)
% A page is the cubic-augmented direct Matérn interpolation system of one donor.
% The local coordinates have unit h. Its inward normal and tangent are orthonormal.
ids=ids(:); m=numel(ids);
assert(isscalar(a) && k>=4 && k<=20 && k==fix(k))
assert(isscalar(nu) && any(nu==[4 3.5 3 2.5]) && abs(c.alpha*c.h-.05)<1e-14)
idx=1+mod(ids-1+a+(0:k-1),c.N);
tx=c.tau(ids,1); ty=c.tau(ids,2); X=c.X(:,1); Y=c.X(:,2);
dx=(reshape(X(idx),m,k)-X(ids))/c.h; dy=(reshape(Y(idx),m,k)-Y(ids))/c.h;
page=@(x) reshape(x.',size(x,2),1,[]);
t=page(dx.*tx+dy.*ty); n=page(dy.*tx-dx.*ty);
r=hypot(X(ids)/4,Y(ids));
f=page(.5*c.h*(tx.^2/4+ty.^2)./r); g=page(.75*c.h*tx.*ty./r);
[B,C]=bg_features(t,n,f,g,nu);
F=pagemtimes(B,C);
U=t/7;
P=cat(2,ones(k,1,m),U,U.^2,U.^3);
dist2=(t-pagetranspose(t)).^2+(n-pagetranspose(n)).^2;
K=bg_tail(dist2,nu)+pagemtimes(F,pagetranspose(B));
A=[K,P;pagetranspose(P),zeros(4,4,m)];
invA=pagemldivide(A,repmat(eye(k+4,k),1,1,m));
row=pagetranspose(invA);
% Remove roundoff in the four moments by a minimum-norm correction.
Pt=pagetranspose(P); G=pagemldivide(pagemtimes(Pt,P),Pt);
R=struct('row',row,'t',t,'n',n,'F',F,'P',P,'G',G,'f',f,'g',g,'nu',nu);
[~,d,dd]=bg_tail(t.^2+n.^2,nu);
lap=4*t.^2.*dd+2*(1-2*f.*n).*d;
p=zeros(4,1,m); p(3,1,:)=2/49;
R.lap=bg_apply(R,lap,p);
end
