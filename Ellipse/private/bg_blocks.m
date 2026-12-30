function B=bg_blocks(owner,shift,c)
% B=[available width, first local offset, strong sites to the left/right].
% Projection uses the actual shifted stencil, clamped to the old strong run.
N=c.N; k=c.k; rbf=owner<=c.K;
if all(rbf)
    L=(k-1)*ones(N,1); R=L;
else
    L=zeros(N,1); R=L;
    for j=1:k-1
        L=L+(L==j-1 & circshift(rbf,j));
        R=R+(R==j-1 & circshift(rbf,-j));
    end
end
width=min(k,1+L+R);
assert(all(width(rbf)>=4))
center=1+mod((0:N-1)'+shift,N);
a=double(c.orig(center))+shift;
a=min(max(a,max(-L,1-width)),min(0,R-width+1));
B=[width,a,L,R];
end
