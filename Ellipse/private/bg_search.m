function result=bg_search(S,F,scale,rho,initial,groups)
% 与 Shu 共用曲率选峰准则。每次取该模板对应的椭圆几何组。
[n,~]=size(initial); k=size(F,1);
Y=nan(n,41); Y(:,S.probeOrders)=initial;
Z=Y(:,1:5:41)-S.logShift(1:5:41);
coarse=curvature(Z,.5);
[best,b]=max(coarse,[],2); c=1+5*b;
distance=abs((1:7)-b);
rival=any((coarse>.85*best & distance>0) | (coarse>.22*best & distance>1),2);
full=rival | best<=.08;
    Y=fill_orders(Y,S,F,groups,(1:n)',c+[-2 -1 1 2]);
    J=c+(-2:2);
    Z=Y((1:n)'+n*(J-1))-S.logShift(J);
    K=curvature(Z,S.step);
    [~,side]=max(K,[],2); direction=side-2;
    valley=K(:,2)<min(K(:,1),K(:,3));
    flat=max(K,[],2)-min(K,[],2)<.05*abs(best);
    full=full | valley | flat;
    I=find(direction~=0 & ~full);
    if ~isempty(I), Y=fill_orders(Y,S,F,groups,I,c(I)+direction(I).*[3 4]); end
    I=find(~full & b>=4);
    Y=fill_orders(Y,S,F,groups,I,39*ones(size(I)));
    Z=Y-log(scale)-S.logShift; Z=Z-Z(:,1);
    [peak,idx]=max(curvature(Z,S.step),[],2,'omitnan');
    j=idx+1;
    full=full | peak<.12 | (abs(j-c)>=4 & j~=40 & j~=2);
m=nnz(full);
if m>0
    [r,a]=find(isnan(Y) & full);
    Y=fill_pairs(Y,S,F,groups,r,a);
    Z=Y(full,:)-log(scale(full))-S.logShift; Z=Z-Z(:,1);
    slope=diff(Z,1,2)/S.step;
    [p,h]=max(curvature(Z,S.step),[],2);
    linear=std(slope(:,8:end),0,2)<=.12*max(mean(abs(slope(:,8:end)),2),eps);
    low=linear & rho(full)>.70 & p<.012;
    h=h+1; h(low)=1; h(~low & p<=0)=41;
    j(full)=h;
end
result=(j+5)/10;

for boundary=1:2
    col=10*boundary;
    I=find(j==col);
    if isempty(I), continue; end
    assert(all(isfinite(Y(I,col))))
    B=pagemtimes(S.fine(:,:,groups(I),boundary),F(:,:,I));
    extra=reshape(.5*log(sum(reshape(B,k,[]).^2,1)),4,[])';
    z=[extra(:,1:2),Y(I,col),extra(:,3:4)]-S.fineShift(boundary,:);
    [peak,at]=max(curvature(z,.005),[],2);
    assert(all(isfinite(peak) & peak>0),'No positive peak at the regularity boundary.')
    result(I)=(200*boundary+98+at)/200;
end
end

function Y=fill_orders(Y,S,F,groups,I,ids)
if isempty(I), return; end
pos=I+size(Y,1)*(ids-1); need=isnan(Y(pos));
if ~any(need,'all'),return;end
r=repmat(I,1,size(ids,2));
Y=fill_pairs(Y,S,F,groups,r(need),ids(need));
end

function Y=fill_pairs(Y,S,F,groups,r,a)
% Each geometry group has its own 39 Cholesky factors.
page=a(:)+39*(groups(r(:))-1);
V=pagemtimes(S.individual(:,:,page),F(:,:,r));
Y(r(:)+size(Y,1)*(a(:)-1))=.5*log(reshape(sum(V.^2,1),[],1));
end

function K=curvature(Z,h)
slope=diff(Z,1,2)/h;
mid=.5*(slope(:,2:end)+slope(:,1:end-1));
K=(diff(slope,1,2)/h)./(1+mid.^2).^1.5;
end
