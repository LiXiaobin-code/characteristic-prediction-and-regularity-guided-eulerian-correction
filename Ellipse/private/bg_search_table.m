function S=bg_search_table(S,fine)
% Reindex the saved Burgers factors by kernel order and geometry group.
k=S.k; ng=size(S.Qdet,3);
nu=S.mGrid(:)'-1;
assert(k==20 && ng==S.N/4+1 && norm(nu-(1:41)/10,inf)<1e-12)
assert(strcmp(S.version,'ellipse20-curvature-025-v1') && S.detScale==.025)
face=mod((1:S.N)'+S.orig+9,S.N/2);
expected=mod((0:S.N-1)'+S.orig+(0:k-1),S.N)+1;
rev=face>S.N/4;
expected(rev,:)=fliplr(expected(rev,:));
assert(isequal(S.idx,expected) && isequal(S.group,1+min(face,S.N/2-face)))
assert(all(diff(S.ref(:,40:41),1,2)>0) && all(isfinite(S.baseline),'all'))
Q=reshape(S.Qdet,k,39,k,ng);
S.probeOrders=[1:5:31 33:41];
S.probe=reshape(Q(:,S.probeOrders(1:14),:,:),k*14,k,ng);
S.individual=reshape(permute(Q,[1 3 2 4]),k,k,39*ng);
S.step=nu(2)-nu(1);
S.logShift=.5*((nu-1)*log(2)+gammaln(nu));
% nu = 1, 2 with auxiliary samples at +/- 0.005 and +/- 0.010.
assert(isequal(size(fine),[4*k k ng 2]))
S.fine=fine;
v=(1:2)'+(-2:2)/200;
S.fineShift=.5*((v-1)*log(2)+gammaln(v));
end
