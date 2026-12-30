function [q,b,l,r,maxNorm]=bg_moments(cfg,ids,R)
% 12 Gauss points on each half. Basis 1 and xi=2z. Also check faces and quarter sites.
j=(1:11)'; off=j./sqrt(4*j.^2-1);
[V,D]=eig(diag(off,1)+diag(off,-1)); z=(diag(D)+1)/4;
x=[-z;z;-.5;.5;-.25;.25]; g=[V(1,:)';V(1,:)'].^2/2;
idx=ids(:); ns=numel(idx);
ang=ppval(cfg.geo.to_theta,2*pi*(cfg.s(idx)+cfg.h*x')/cfg.L);
dx=(2*cos(ang)-cfg.X(idx,1))/cfg.h; dy=(sin(ang)-cfg.X(idx,2))/cfg.h;
t=reshape((dx.*cfg.tau(idx,1)+dy.*cfg.tau(idx,2))',[],1,ns);
n=reshape((dy.*cfg.tau(idx,1)-dx.*cfg.tau(idx,2))',[],1,ns);
B=bg_features(t,n,R.f,R.g,R.nu);
K=bg_tail((R.t-pagetranspose(t)).^2+(R.n-pagetranspose(n)).^2,R.nu)+pagemtimes(R.F,pagetranspose(B));
v=pagetranspose(t)/7; P=[ones(size(v));v;v.^2;v.^3];
W=bg_apply(R,K,P);
k=size(W,1);
q=reshape(pagemtimes(W(:,1:24,:),g),k,[])';
b=reshape(pagemtimes(W(:,1:24,:),6*x(1:24).*g),k,[])';
l=reshape(W(:,25,:),k,[])'; r=reshape(W(:,26,:),k,[])';
maxNorm=reshape(max(sum(abs(W),1),[],2),[],1);
end
