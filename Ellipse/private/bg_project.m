function modes=bg_project(old,ids,c,A)
% Project a strong cell on its own contiguous stencil. Copy old DG/FV modes.
modes=old.modes; u=old.values;
ids=ids(:); ids=ids(old.owner(ids)<=c.K);
if isempty(ids), return; end
s=old.blocks(ids,1:2);
key=s(:,1)-1+c.k*(-s(:,2)+c.k*(double(old.owner(ids))-1));
for v=unique(key)'
    J=ids(key==v); i=J(1);
    k=old.blocks(i,1); a=old.blocks(i,2); ell=old.owner(i);
    if k==20 && (a==-10 || a==-9)
        side=a+11;
        q=A.q(J,:,ell,side); b=A.b(J,:,ell,side);
    else
        R=bg_system(c,J,a,k,c.nuLib(ell));
        [q,b]=bg_moments(c,J,R);
    end
    idx=1+mod(J-1+a+(0:k-1),c.N);
    delta=reshape(u(idx),numel(J),k)-u(J);
    modes(J,:)=[u(J)+sum(q.*delta,2),sum(b.*delta,2)];
end
end
