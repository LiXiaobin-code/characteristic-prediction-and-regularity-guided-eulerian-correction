function [raw,s,chosen]=surface_detect(m,u,raw)
if nargin<3, raw=surface_regularity(u,m.cache); end
s=raw; chosen=(1:m.N)';
for j=1:size(m.candidate,2)
    J=m.candidate(:,j); I=find(J>0);
    take=I(raw(J(I))>s(I));
    chosen(take)=J(take);
    s(take)=raw(J(take));
end
assert(isequal(s,raw(chosen)))
end

