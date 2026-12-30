function w=bg_cardinal(R,t,n)
% Direct kernel right-hand side at the actual point, no fitted solution derivatives.
t=reshape(t,1,1,[]); n=reshape(n,1,1,[]);
B=bg_features(t,n,R.f,R.g,R.nu);
K=bg_tail((R.t-t).^2+(R.n-n).^2,R.nu)+pagemtimes(R.F,pagetranspose(B));
v=t/7; p=[ones(size(v));v;v.^2;v.^3];
w=bg_apply(R,K,p);
end
