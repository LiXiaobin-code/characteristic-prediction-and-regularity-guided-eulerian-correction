function L=bg_laplacian(c,A,level,starts,rows)
% starts(i) is the first node's signed offset from target i.
if nargin<5, rows=(1:c.N)'; end
rows=rows(:); count=numel(rows); pos=1-starts(rows);
ell=level(rows);
assert(all(ell>=1 & ell<=c.K & pos>=1 & pos<=c.k))
row=rows+c.N*((ell-1)+c.K*(pos-1));
assert(all(A.good(row)),'Rejected Laplacian row requested.')
idx=mod(rows-1+starts(rows)+(0:c.k-1),c.N)+1;
base=rows+c.N*c.k*((ell-1)+c.K*(pos-1));
V=A.lap(base+c.N*(0:c.k-1));
L=sparse(repmat((1:count)',1,c.k),idx,V,count,c.N)/c.h^2;
end
