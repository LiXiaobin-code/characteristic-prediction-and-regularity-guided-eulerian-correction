function modes = shu_initial(N,useChord,weak)
% 沿各分段积分得到单元均值 q 和 P1 系数 b。纯 FV 初投影使用弦坐标。
h = 2*pi/N;
if nargin<3, weak=true(N,1); end
assert(islogical(weak) && isequal(size(weak),[N 1]));
[~,cuts] = shu_profile(0);
extra = cuts(abs(cuts/h-round(cuts/h))>1e-9);
edges = sort([linspace(0,2*pi,N+1),extra]).';
mid = (edges(1:end-1)+edges(2:end))/2;
radius = diff(edges)/2;
ids = min(floor(mid/h),N-1);
keep = weak(ids+1);
mid = mid(keep); radius = radius(keep); ids = ids(keep);
if isempty(ids), modes=zeros(N,2); return; end
% 18 点 Gauss-Legendre 的正半轴节点与权重，端点用正弦换元。
z = [.084775013041735292 .25188622569150548 .41175116146284263 ...
     .55977083107394754 .69168704306035322 .80370495897252314 ...
     .8926024664975557 .95582394957139782 .99156516842093101];
w = [.16914238296314391 .16427648374583304 .15468467512626555 ...
     .14064291467065093 .1225552067114787 .10094204410628728 ...
     .076425730254889565 .049714548894969394 .021616013526481497];
z = [-fliplr(z),z]; w = [fliplr(w),w];
t = mid + radius.*sin(pi*z/2);
delta = t-(ids+.5)*h;
wt = w.*radius*pi/2.*cos(pi*z/2);
if useChord
    xi = tan(delta)/tan(h/2);
    wt = wt./(2*tan(h/2)*cos(delta).^2);
else
    xi = 2*delta/h;
    wt = wt/h;
end
f = wt.*shu_profile(t);
q = accumarray(ids+1,sum(f,2),[N 1]);
b = accumarray(ids+1,sum(3*xi.*f,2),[N 1]);
for a = pi*[.2 .4 .6 .8 1.4 1.6]
    if abs(a/h-round(a/h))>1e-9, b(floor(a/h)+1)=0; end
end
modes = [q,b];
end
