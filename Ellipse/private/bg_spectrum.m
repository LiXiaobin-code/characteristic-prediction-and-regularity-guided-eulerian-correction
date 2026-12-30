function [S,fine]=bg_spectrum(cfg)
% 归一化二维 Matérn 核，椭圆的每组弦距独立构造 41 阶谱参考。
% 仅预处理用 Advanpix。实际推进用 double 作用于模板的首值和差值。
assert(~isempty(which('mp')),'请将 Advanpix Multiprecision Computing Toolbox 加入 MATLAB 路径。');
digits=mp.Digits(); threads=mp.NumberOfThreads(); override=mp.OverrideDoubleBasicArrays();
restore=onCleanup(@() reset_mp(digits,threads,override));
mp.NumberOfThreads(1); mp.OverrideDoubleBasicArrays(false); mp.Digits(34);
N=cfg.N; k=cfg.k; X=cfg.X; ng=N/4+1; clockStart=tic;
assert(mod(N,4)==0 && k==20 && all(ismember(cfg.orig,[-10 -9])))
assert(isequal(cfg.idx,mod((0:N-1)'+cfg.orig+(0:k-1),N)+1))
fprintf('N=%d k=%d mp=%s\n',N,k,which('mp'));

%% 轴对称的模板按同一方向重排。先核验弦距，避免在不同几何上复用矩阵。
% 第 i 个模板中点为第 i+orig(i)+9 个面。面编号从 0 开始。
face=mod((1:N)'+cfg.orig+9,N/2);
group=1+min(face,N/2-face);
canonical=1+mod((0:N/4)'+(-10:9),N);
idx=cfg.idx;
reverse=face>N/4;
idx(reverse,:)=fliplr(idx(reverse,:));
[i,j]=find(tril(true(k),-1));
dist=hypot(X(idx(:,i),1)-X(idx(:,j),1),X(idx(:,i),2)-X(idx(:,j),2));
dist=reshape(dist,N,[]);
d0=hypot(X(canonical(:,i),1)-X(canonical(:,j),1),X(canonical(:,i),2)-X(canonical(:,j),2));
d0=reshape(d0,ng,[]);
symmetryGap=max(abs(dist-d0(group,:)),[],'all')/cfg.h;
assert(symmetryGap<1e-9,'椭圆镜像模板的弦距偏差过大，最大值为 %.3g h。',symmetryGap);
hmin=vecnorm(X-circshift(X,1),2,2);
alpha=cfg.detAlpha;
assert(cfg.detScale==.025 && abs(alpha*median(min(hmin,circshift(hmin,-1)))-.025)<2e-15)
fprintf('alpha=%.17g, symmetry defect=%.4g h\n',alpha,symmetryGap);

%% 相同节点对只算一次核值。按相隔格数选各组实际最小/最大弦距的中点展开。
p=canonical(:,i); q=canonical(:,j);
[pairs,~,pairId]=unique([p(:),q(:)],'rows');
pairId=reshape(pairId,ng,[]);
gap=abs(pairs(:,1)-pairs(:,2)); gap=min(gap,N-gap);
P=exact_mp(X(pairs(:,1),:))-exact_mp(X(pairs(:,2),:));
z=exact_mp(alpha).*sqrt(sum(P.^2,2));
zd=double(z);
z0=exact_mp((accumarray(gap,zd,[],@min)+accumarray(gap,zd,[],@max))/2);
t=z./z0(gap)-1;
assert(max(abs(double(t)))<3e-4,'核值展开区间过大。');
fprintf('unique distances=%d, max Taylor argument=%.4g\n',numel(z),max(abs(double(t))));

%% R=L^{-1} T^{-1}。T f=[f_1;f_2-f_1;...;f_k-f_1]，LL''=K。
% R 的第一列就是 L^{-1} 乘常数向量。log(||RT||_2)=-log(lambda_min(K))/2。
T=eye(k); T(2:end,1)=-1;
orders=[20*(1:41),198,199,201,202,398,399,401,402];
Q=zeros(k,k,41,ng); baseline=zeros(ng,41); ref=baseline;
fine=zeros(4*k,k,ng,2);
for a=1:numel(orders)
    nu=mp(orders(a))/200;
    phi=kernel_near_chord(z0,t,gap,nu);
    vals=reshape(phi(pairId(:)),ng,[]);
    R=batch_factor(vals,ng,k);
    if a>41
        rows=(1:k)+k*mod(a-42,4);
        fine(rows,:,:,1+floor((a-42)/4))=R;
        fprintf('fine nu=%.3f  elapsed %.2f s\n',orders(a)/200,toc(clockStart));
        continue
    end
    Q(:,:,a,:)=reshape(R,k,k,1,ng);
    baseline(:,a)=log(reshape(vecnorm(R(:,1,:),2,1),ng,1));
    B=pagemtimes(R,T);
    for r=1:ng
        ref(r,a)=log(norm(B(:,:,r),2))-baseline(r,a);
    end
    if mod(a,5)==0 || a==1 || a==41
        fprintf('nu=%.1f  elapsed %.2f s\n',a/10,toc(clockStart));
    end
end
assert(all(isfinite(Q),'all') && all(isfinite(ref),'all') && all(ref(:,41)>ref(:,40)));

%% 独立复算高曲率处、第一象限内部及低曲率处的核矩阵。
mp.Digits(55);
factorGap=0; spectrumGap=0;
for r=[1,round(ng/2),ng]
    Y=exact_mp(X(canonical(r,:),:));
    Z=exact_mp(alpha)*sqrt((Y(:,1)-Y(:,1)').^2+(Y(:,2)-Y(:,2)').^2);
    b=Z>0;
    for a=[1,10,20,40,41,42:49]
        v=mp(orders(a))/200;
        K=mp(ones(k)); zz=Z(b);
        K(b)=mp(2)^(1-v)/gamma(v)*zz.^v.*besselk(v,zz);
        C=chol(K,'lower')\mp(eye(k));
        R=double(C/mp(T));
        if a<=41
            saved=Q(:,:,a,r);
            reference=double(log(norm(C,2))-log(norm(C*mp(ones(k,1)))));
            spectrumGap=max(spectrumGap,abs(ref(r,a)-reference));
        else
            rows=(1:k)+k*mod(a-42,4);
            saved=fine(rows,:,r,1+floor((a-42)/4));
        end
        factorGap=max(factorGap,max(abs(R-saved)./(1+abs(R)),[],'all'));
    end
end
fprintf('55-digit checks: scaled factor %.4g, log spectral reference %.4g\n',factorGap,spectrumGap);
assert(factorGap<2e-9 && spectrumGap<2e-10,'检测核高精度检查未通过。');
S=struct('N',N,'k',k,'X',X,'group',group,'idx',idx,'alpha',alpha, ...
    'orig',cfg.orig,'detScale',cfg.detScale,'version','ellipse20-curvature-025-v1', ...
    'mGrid',1+(1:41)'/10,'baseline',baseline,'ref',ref,'symmetryGap',symmetryGap, ...
    'factorGap',factorGap,'spectrumGap',spectrumGap);
S.high=reshape(Q(:,:,41,group),k,k,N);
S.mid=reshape(Q(:,:,40,:),k,k,ng);
S.Qdet=reshape(permute(Q(:,:,1:39,:),[1,3,2,4]),k*39,k,ng);
fprintf('Tail increment range [%.9g,%.9g]. Elapsed %.1f s\n', ...
    min(diff(ref(:,40:41),1,2)),max(diff(ref(:,40:41),1,2)),toc(clockStart));
end

function phi=kernel_near_chord(z0,t,gap,v)
% 归一化 Matérn 满足 z phi''=(2v-1)phi'+z phi。对 z=z0(1+t) 逐次递推。
c=mp(2)^(1-v)/gamma(v);
u=c*z0.^v.*besselk(v,z0);
w=-c*z0.^(v+1).*besselk(abs(v-1),z0);
coeff=mp(zeros(numel(z0),14));
coeff(:,1)=u; coeff(:,2)=w;
prev=mp(zeros(size(z0)));
for n=0:11
    next=((n+1)*(2*v-1-n)*w+z0.^2.*(u+prev))/((n+1)*(n+2));
    coeff(:,n+3)=next;
    prev=u; u=w; w=next;
end
phi=coeff(gap,end);
for n=size(coeff,2)-1:-1:1
    phi=phi.*t+coeff(gap,n);
end
end

function Q=batch_factor(vals,ng,k)
% 每个向量元素对应一个独立模板。在模板维度上并行作 Cholesky 与三角求解。
L=cell(k); R=cell(k); Q=zeros(k,k,ng);
d=mp(ones(ng,1)); index=0;
for j=1:k
    for i=j:k
        if i==j
            v=d;
        else
            index=index+1;
            v=vals(:,index);
        end
        for r=1:j-1
            v=v-L{i,r}.*L{j,r};
        end
        if i==j
            assert(all(v>0),'Matérn 核未通过正定性检查。');
            L{i,j}=sqrt(v);
        else
            L{i,j}=v./L{j,j};
        end
    end
end
for i=1:k
    for j=1:i
        v=d*double(j==1 || j==i);
        for r=j:i-1
            v=v-L{i,r}.*R{r,j};
        end
        R{i,j}=v./L{i,i};
        Q(i,j,:)=double(R{i,j});
    end
end
end

function y=exact_mp(x)
% 保留 binary64 的全部有效位。
[f,e]=log2(abs(x));
a=floor(f*2^26); b=(f*2^26-a)*2^27;
y=mp(sign(x)).*(mp(a)*2^27+mp(b)).*(mp(2).^mp(e-53));
end

function reset_mp(d,t,o)
mp.Digits(d); mp.NumberOfThreads(t); mp.OverrideDoubleBasicArrays(o);
end
