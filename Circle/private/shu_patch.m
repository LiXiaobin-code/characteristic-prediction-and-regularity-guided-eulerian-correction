function [work,history] = shu_patch(old,predicted,core,old_raw,raw,pad,cfg)
%SHU_PATCH 从核心外扩，在固定人工边界保存旧层和第一次预测的面迹与外侧均值。
% history 下标为 [补丁内单元, 1左/2右, 1旧层/2预测层]。
N = cfg.N;
k = double(cfg.W.k);
b = k/2;
assert(k==20 && pad>=b && pad==floor(pad),'N=%d，补丁扩展格数 %g 不合适。',N,pad);
core = logical(core(:));
% Shu 原有的双时刻人工边界支撑要求 s>=3，与单元分区的 sR 分开。
supportMin = 3;
eligible = (old_raw(:)>=supportMin) & (raw(:)>=supportMin) & ~core & (old.owner(:)<=4);
history.traces = nan(N,2,2);
history.means = nan(N,2,2);

%% 周期环上先向两侧各扩 pad 格，再检查每个候选面的 20 点模板
% 面 f 位于单元 f 的左端，候选支撑从 f-b 到 f+b-1。
idx = mod((-pad:N+pad-1)',N)+1;
count = [0;cumsum(double(core(idx)))];
work = count(2*pad+2:end) > count(1:N);
if ~any(work) || all(work)
    return
end
idx = mod((-b:N+b-2)',N)+1;
count = [0;cumsum(double(eligible(idx)))];
certified = count(k+1:end)-count(1:N)==k;

% 每个间隔保留最靠两端的合格面之间的外侧单元。间隔不足 b 格时合并补丁。
first = find(~work & circshift(work,1));
last = find(~work & circshift(work,-1));
if last(1)<first(1)
    last = [last(2:end);last(1)+N];
end
for r = 1:numel(first)
    faces = mod((first(r):last(r)+1)'-1,N)+1;
    ok = certified(faces);
    a = find(ok,1,'first');
    d = find(ok,1,'last');
    if isempty(a) || d-a<b
        work(faces(1:end-1)) = true;
    else
        work(faces(1:a-1)) = true;
        work(faces(d:end-1)) = true;
    end
end
assert(~any(core & ~work),'N=%d，计算补丁未覆盖全部核心。',N);
if all(work)
    return
end

%% 双时刻核验。面内 10 个缓冲节点与面外 10 个节点夹住人工边界。
boundary = [work & ~circshift(work,1),work & ~circshift(work,-1)];
[inside,side] = find(boundary);
direction = 2*side-3;
support = mod(inside-1 + direction.*(1-b:b),N)+1;
assert(all(eligible(support),'all') && all(work(support(:,1:b)),'all') ...
    && ~any(work(support(:,b+1:k)),'all'),'N=%d，人工边界支撑核验失败。',N);
donor = support(:,b+1);
% 左边界取外侧单元右迹，右边界取外侧单元左迹。
offset = 2-side-b;
blocks = zeros(N,3);
blocks(donor,:) = [k*ones(size(donor)),offset,offset];
cols = (1:4)+4*(k-1)+80*(b-1)+1600*6;
norms = cfg.weightNorm(cols);
assert(all(isfinite(norms) & norms>0 & norms<10),'N=%d，人工边界权重异常。',N);

%% 旧层采用旧 RBF 阶数，预测端采用固定参考阶。二者使用同一面支撑。
slot = find(boundary);
traceId = sub2ind([numel(donor),2],(1:numel(donor))',3-side);
for t = 1:2
    if t==1
        u = old.values;
        owner = old.owner;
    else
        u = predicted;
        owner = ones(N,1);
    end
    [~,traces] = shu_evaluate(u,owner,blocks,old.modes,donor,cfg,6);
    modes = shu_evaluate(u,owner,blocks,old.modes,donor,cfg,0);
    history.traces(slot+(t-1)*2*N) = traces(traceId);
    history.means(slot+(t-1)*2*N) = modes(donor,1);
    assert(isequal(isfinite(history.traces(:,:,t)),boundary) ...
        && isequal(isfinite(history.means(:,:,t)),boundary), ...
        'N=%d，人工边界第 %d 个时刻的数据不完整。',N,t);
end
end
