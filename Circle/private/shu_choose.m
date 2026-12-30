function [reg,starts,shift,owner,short] = shu_choose(raw,cfg)
% 在第一次预测的 raw 上平移模板。starts 是相对目标点的首节点偏移。
% owner=1,...,4 对应 nu=4,3.5,3,2.5，owner=5,6 分别对应 DG 和 FV。
N = numel(raw);
orig = double(cfg.orig(:));
reg = raw;
starts = orig;
shift = zeros(N,1);
label = classify(raw,cfg.cutoffs);

%% 先近后远，同距先左后右。仅当正则性严格提高时替换当前候选。
for r = 1:cfg.maxShift
    for d = [-r,r]
        j = mod((0:N-1)'+d,N)+1;
        first = orig(j)+d;
        ids = find(raw(j)>reg & first~=orig & first>=-19 & first<=0);
        level = label(j(ids));
        strong = level<=4;
        % good 的列号是目标点在候选模板内的 1 基序号 1-first。
        pos = level(strong)-4*first(ids(strong));
        ok = ~strong;
        ok(strong) = cfg.good(pos);
        ids = ids(ok);
        reg(ids) = raw(j(ids));
        starts(ids) = first(ids);
        shift(ids) = d;
    end
end
owner = classify(reg,cfg.cutoffs);
starts(owner>=5) = orig(owner>=5);

%% 两个弱区间隔不足四个同侧节点时，把整段并入 DG。
rbf = owner<=4;
short = false(N,1);
head = find(rbf & ~circshift(rbf,1));
for k = 1:numel(head)
    group = mod(head(k)-1+(0:3),N)+1;
    stop = find(~rbf(group),1);
    if ~isempty(stop)
        short(group(1:stop-1)) = true;
    end
end
owner(short) = 5;
starts(short) = orig(short);
end

function owner = classify(s,cutoffs)
% Classes used for stencil selection and initial data. Later orders use both times.
[rbf,dg,fv] = classify_s(s);
owner = 4*ones(size(s));
owner(dg) = 5;
owner(fv) = 6;
owner(rbf & s>cutoffs(3)) = 3;
owner(rbf & s>cutoffs(4)) = 2;
owner(rbf & s>cutoffs(5)) = 1;
end
