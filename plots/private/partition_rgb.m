function rgb = partition_rgb(V,p,t,owner,cap)
% Smooth shading only on the RBF-FD region.
J=t(V.face,:);
x=V.W(:,1).*p(J(:,1),:)+V.W(:,2).*p(J(:,2),:)+V.W(:,3).*p(J(:,3),:);
if cap
    n=x./[2 1.4 1.6].^2;
else
    a=2; b=1.9; c=sqrt(a^2-b^2);
    n=(sum(x.^2,2)+b^2-1).*x-2*[a*(a*x(:,1)-c),b^2*x(:,2),zeros(size(x,1),1)];
end
n=(n./vecnorm(n,2,2))*V.R;
n(n(:,3)<0,:)=-n(n(:,3)<0,:);
light=.81+.17*n(:,3)+.075*n(:,2)-.06*n(:,1);
rgb=light.*[.875 .922 .956]+.09*max(0,n*[-.25;.35;.903]).^35;
region=owner(V.face);
rgb(region==4,:)=repmat([0 120 111]/255,nnz(region==4),1);
rgb(region==5,:)=repmat([250 128 36]/255,nnz(region==5),1);
end
