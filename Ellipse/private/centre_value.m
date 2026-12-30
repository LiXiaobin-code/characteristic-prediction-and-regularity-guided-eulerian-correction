function [v,maxW]=centre_value(q,c,op,donor,d,t,n)
% As in bg_old_value with only strong donors and nu = 4.
v=zeros(c.N,1); maxW=0;
side=1+(d>=0);
for j=1:2
    I=find(side==j);
    if isempty(I),continue;end
    a=j-1-c.k/2;
    [v(I),w]=bg_full_feet(q,c,op{j},donor(I),t(I),n(I),a);
    maxW=max(maxW,w);
end
assert(all(isfinite(v)) && maxW<10)
end
