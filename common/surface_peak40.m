function result=surface_peak40(X,F,alpha,ids,rho,lowN,N4,N41,refineThresholds)
% Coarse, local and full searches follow shu_search, using location-dependent factors.
n=size(F,2);
scale=vecnorm(F,2,1)';
v=(1:41)/10;shift=.5*((v-1)*log(2)+gammaln(v));
Y=nan(n,41);Y(:,[1 40 41])=[lowN,N4,N41];
fill((1:n)',repmat([6:5:31 33:39],n,1))
Z=Y(:,1:5:41)-shift(1:5:41);
coarse=curvature(Z,.5);
[best,b]=max(coarse,[],2);c=1+5*b;
distance=abs((1:7)-b);
rival=any((coarse>.85*best & distance>0) | (coarse>.22*best & distance>1),2);
full=rival | best<=.08;
fill((1:n)',c+[-2 -1 1 2])
J=c+(-2:2);
Z=Y((1:n)'+n*(J-1))-reshape(shift(J),size(J));
K=curvature(Z,.1);[~,side]=max(K,[],2);direction=side-2;
valley=K(:,2)<min(K(:,1),K(:,3));
flat=max(K,[],2)-min(K,[],2)<.05*abs(best);
full=full|valley|flat;
I=find(direction~=0 & ~full);
if ~isempty(I),fill(I,c(I)+direction(I).*[3 4]);end
I=find(~full & b>=4);
if ~isempty(I),fill(I,39*ones(size(I)));end
Z=Y-log(scale)-shift;Z=Z-Z(:,1);
[peak,idx]=max(curvature(Z,.1),[],2,'omitnan');j=idx+1;
full=full | peak<.12 | (abs(j-c)>=4 & j~=40 & j~=2);
if any(full)
    fill(find(full),repmat(1:41,nnz(full),1))
    Z=Y(full,:)-log(scale(full))-shift;Z=Z-Z(:,1);
    slope=diff(Z,1,2)/.1;
    [p,h]=max(curvature(Z,.1),[],2);
    linear=std(slope(:,8:end),0,2)<=.12*max(mean(abs(slope(:,8:end)),2),eps);
    low=linear & rho(full)>.70 & p<.012;
    h=h+1;h(low)=1;h(~low & p<=0)=41;
    j(full)=h;
end
result=(j+10)/10;
% The cyclide uses only nu = 0.1, 0.2, ..., 4.1.
if ~refineThresholds, return, end
% On the cap, resolve peaks close to s = 1.5 or 2.5 on a finer grid.
for col=[5 15]
    I=find(j==col);if isempty(I),continue;end
    q=col*20+[-2 -1 1 2];
    extra=reshape(curve(I,repmat(q,numel(I),1)),numel(I),4);
    vv=(col*20+(-2:2))/200;
    z=[extra(:,1:2),Y(I,col),extra(:,3:4)]-.5*((vv-1)*log(2)+gammaln(vv));
    [peak,at]=max(curvature(z,.005),[],2);
    assert(all(isfinite(peak)&peak>0),'Nonpositive curvature at a refined threshold.')
    result(I)=(200+20*col-2+at)/200;
end
    function fill(rows,orders)
        pp=rows+n*(orders-1);need=isnan(Y(pp));
        if ~any(need,'all'),return;end
        rr=repmat(rows,1,size(orders,2));
        Y(pp(need))=curve(rr(need),orders(need)*20);
    end
    function values=curve(r,nu)
        if numel(nu)>numel(r),r=repmat(r,1,size(nu,2));end
        values=curve40_mex(X,F,alpha,ids,r(:),nu(:),880000);
        assert(all(isfinite(values)))
    end
end
function K=curvature(Z,h)
slope=diff(Z,1,2)/h;
mid=.5*(slope(:,2:end)+slope(:,1:end-1));
K=(diff(slope,1,2)/h)./(1+mid.^2).^1.5;
end
