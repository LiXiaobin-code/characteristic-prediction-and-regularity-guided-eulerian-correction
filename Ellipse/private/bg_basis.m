function A=bg_basis(c)
% Each row is indexed by (target, kernel index, target position in stencil).
N=c.N; k=c.k; K=c.K; id=(1:N)'; b=k/2;
assert(isequal(c.nuLib,[4 3.5 3 2.5]) && c.k==20 && abs(c.alpha*c.h-.05)<1e-14)
A.lap=zeros(N,k,K,k); A.good=false(N,K,k);
A.normLap=zeros(N,K,k); A.normPoint=zeros(N,K,k);
A.q=zeros(N,k,K,2); A.b=A.q; A.l=A.q; A.r=A.q;
% Match Shu's endpoint support condition. On a circle this is
% sin(h*min(j,k-1-j)) >= 4*sin(h/2), for zero-based position j.
near=vecnorm(c.X-circshift(c.X,1),2,2);
dc=median(min(near,circshift(near,-1)));
for a=-(k-1):0
    v=1-a;
    L=c.X(1+mod(id-1+a,N),:)-c.X;
    R=c.X(1+mod(id-1+a+k-1,N),:)-c.X;
    inside=min(-sum(L.*c.tau,2),sum(R.*c.tau,2))>=2*dc;
    if ~any(inside), continue; end
    for ell=1:K
        nu=c.nuLib(ell);
        sys=bg_system(c,id,a,k,nu);
        lap=reshape(sys.lap,k,[])';
        A.lap(:,:,ell,v)=lap;
        lapNorm=sum(abs(lap),2); pointNorm=zeros(N,1);
        if a==-b || a==1-b
            side=a+b+1;
            [A.q(:,:,ell,side),A.b(:,:,ell,side),A.l(:,:,ell,side),A.r(:,:,ell,side),pointNorm]=bg_moments(c,id,sys);
            if ell==1
                if a==-b, A.regLeft=sys; else, A.regRight=sys; end
            end
        end
        % Both directions, with an additional weight test at the actual RK foot during stepping.
        for z=[-6:-1 1:6]/12
            [t,n]=bg_offset(c,id,z);
            w=bg_cardinal(sys,t,n);
            pointNorm=max(pointNorm,reshape(sum(abs(w),1),[],1));
        end
        A.normLap(:,ell,v)=lapNorm; A.normPoint(:,ell,v)=pointNorm;
        A.good(:,ell,v)=inside & isfinite(lapNorm+pointNorm) & lapNorm<80 & pointNorm<10;
        fprintf('nu=%g start=%d valid=%d lap=%.6g point=%.6g\n',nu,a,nnz(A.good(:,ell,v)),max(lapNorm),max(pointNorm));
    end
end
assert(all(A.good(:,:,b:b+1),'all'),'A centered row is inadmissible.')
A.nuLib=c.nuLib;
end
