function [back,audit,res]=surface_adapt(m,old,owner,rawOld,raw,s,pred,rhs,dt,visc)
% 三角形按最弱顶点分区。共顶点处的 RBF 值和弱单元独立迹各自保留。
strong=false(m.N,1); strong(m.t(owner==1,:))=true; strong(m.bd)=false;
d=old.departure; donor=d.donor;
sdep=rawOld(donor); sstar=s;
depLevel=old.order(donor);
fromRbf=old.owner(d.face)==1;
depLevel(~fromRbf | d.factor==0)=0;
% 预计算的每种 Laplace-Beltrami 权重均已通过模板检查。
% 在相同的脚点和实际单侧模板上按需检查低阶插值的残差和权重。
K=numel(m.nuLib); usable=true(m.N,K);
for pass=1:K
    [level,inherit,reselect,recompute,unresolved]=dual_order(...
        sdep,sstar,depLevel,strong,m.nuLib,3,m.delta_s,m.delta0,usable);
    query=find(recompute & fromRbf & d.factor~=0);
    if isempty(query), break; end
    st=m.st; st(d.border,:)=d.support;
    width=20*ones(m.M,1); width(d.border)=d.width;
    [v,ok]=surface_values(m,d.face(query),st,width,[],old.u,d.foot(query,:),level(query));
    if all(ok)
        rhs(query)=d.factor(query).*v;
        break
    end
    reject=query(~ok);
    usable(reject+m.N*(level(reject)-1))=false;
    assert(pass<K,'No valid foot interpolation after checking the available orders.')
end
% 旧弱单元的解只由该供体独立的 P1/P0 迹给出，入流脚点取已给边值。
weak=find(recompute & ~fromRbf);
rhs(weak)=d.factor(weak).*sum(old.q(d.face(weak),:).*d.bary(weak,:),2);
moved=false(m.N,1); L=[];
J=find(recompute); n=numel(J);
if visc>0 && n>0
    % 只构造非参考阶行，按实际核阶读入各自的扩散权重。
    st=m.fd(J,:); v=zeros(n,m.k);
    for code=2:K
        rows=level(J)==code;
        v(rows,:)=m.W(J(rows),:,code);
    end
    % 保留原来移位行的几何与权重检查。若不合格则使用原模板的同阶行。
    [rawOwner,rawLevel]=surface_partition(m,raw);
    rawLevel(rawOwner~=1)=K+1;
    rawOrder=accumarray(m.t(:),repmat(rawLevel,3,1),[m.N 1],@max);
    for row=find(level(J)<rawOrder(J))'
        i=J(row);
        for j=m.fd(i,2:end)
            if norm(m.p(j,:)-m.p(i,:))>.5*m.fdRadius(i), break; end
            ids=m.fd(j,:);
            if rawOrder(j)>level(i) || ~any(ids==i) || isequal(sort(ids),sort(m.fd(i,:))), continue; end
            w=surface_weights(m,i,ids,m.nuLib(level(i)));
            if isempty(w), continue; end
            st(row,:)=ids; v(row,:)=w'; moved(i)=true; break
        end
    end
    L=sparse(repmat((1:n)',m.k,1),st(:),v(:),n,m.N);
end
[back,res]=local_rbf_solve(pred,rhs,L,recompute,visc,dt);
assert(isfinite(res) && res<2e-9*(1+norm(rhs,inf)))
audit=struct('strong',strong,'level',level,'donor',donor,'depLevel',depLevel,...
    'sdep',sdep,'sstar',sstar,'inherit',inherit,'reselect',reselect,...
    'recompute',recompute,'moved',moved,'unresolved',unresolved,'rhs',rhs);
end
