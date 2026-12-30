function [E0,E1,D]=surface_traces(m,id,slots,reverse,dof,nd)
n=numel(slots); cells=mod(slots-1,m.M)+1;
j=floor((slots-1)/m.M)+1; k=mod(j,3)+1; h=mod(k,3)+1;
J=reshape(dof(id(cells),:),n,3);
a=J((1:n)'+n*(k-1)); b=J((1:n)'+n*(h-1));
x=m.p(m.t(cells+(k-1)*m.M),:);
y=m.p(m.t(cells+(h-1)*m.M),:);
mu=cross(y-x,m.normal(cells,:),2); mu=mu./vecnorm(mu,2,2);
V=zeros(n,3);
for i=1:3, V(:,i)=sum(mu.*m.grad(cells,:,i),2); end
V(J(:,1)==J(:,2),:)=0;
if reverse, tmp=a; a=b; b=tmp; end
E0=sparse((1:n)',a,1,n,nd); E1=sparse((1:n)',b,1,n,nd);
D=sparse(repmat((1:n)',3,1),J(:),V(:),n,nd);
end
