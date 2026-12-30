function [back,audit,res,memo]=surface_adapt(m,old,owner,rawOld,raw,s,chosen,pred,rhs,dt,visc,memo)
% 三角形按最弱顶点分区。共顶点处的 RBF 值和弱单元独立迹各自保留。
strong=false(m.N,1); strong(m.t(owner==1,:))=true; strong(m.bd)=false;
d=old.departure; donor=d.donor;
sdep=rawOld(donor); sstar=s;
assert(isequal(sstar,raw(chosen)))
depLevel=old.order(donor);
fromRbf=old.owner(d.face)==1;
depLevel(~fromRbf | d.factor==0)=0;
% 预计算的每种 Laplace-Beltrami 权重均已通过模板检查。
% 在相同的脚点和实际单侧模板上按需检查低阶插值的残差和权重。
K=numel(m.nuLib); usable=true(m.N,K);
for pass=1:K
    [level,inherit,reselect,recompute,unresolved]=dual_order(...
        sdep,sstar,depLevel,strong,m.nuLib,3,m.delta_s,m.delta0,usable);
    % 在同一移位中心取 32 点。始终在目标 i 求导，不能照抄中心 j 的行。
    J=find(recompute);
    centers=chosen(J);
    st=m.fd(centers,:);
    v=zeros(numel(J),m.k);
    shifted=centers~=J;
    if visc>0 && ~isempty(J)
        assert(all(any(st==J,2)) && all(any(m.cache.idx(centers,:)==J,2)))
        dx=vecnorm(m.p(centers,:)-m.p(J,:),2,2);
        assert(all(dx<=m.shiftFraction*min(m.detRadius(J),m.fdRadius(J))))
        for code=2:K
            fixed=~shifted & level(J)==code;
            v(fixed,:)=m.W(J(fixed),:,code);
        end
        failed=false(size(J));
        % Within one time step chosen(i), x, normal and 32 neighbors are fixed.
        % Reuse only a valid row for exactly the same target and kernel order.
        hit=shifted & memo.level(J)==level(J);
        if any(hit), v(hit,:)=memo.weight(memo.pos(J(hit)),:); end
        for row=find(shifted & ~hit)'
            i=J(row);
            w=surface_weights(m,i,st(row,:),m.nuLib(level(i)));
            if isempty(w), failed(row)=true; else, v(row,:)=w.'; end
        end
        good=shifted & ~failed;
        memo.level(:)=0; memo.weight=v(good,:);
        memo.pos(J(good))=1:nnz(good);
        memo.level(J(good))=level(J(good));
        if any(failed)
            reject=J(failed);
            usable(reject+m.N*(level(reject)-1))=false;
            assert(pass<K,'Invalid shifted diffusion stencil after checking available orders.')
            continue
        end
    end
    query=find(recompute & fromRbf & d.factor~=0);
    if isempty(query), break; end
    footStencil=m.st; footStencil(d.border,:)=d.support;
    width=20*ones(m.M,1); width(d.border)=d.width;
    [footValue,ok]=surface_values(m,d.face(query),footStencil,width,[],old.u,d.foot(query,:),level(query));
    if all(ok)
        rhs(query)=d.factor(query).*footValue;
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
n=numel(J);
if visc>0 && n>0
    moved(J)=shifted;
    L=sparse(repmat((1:n)',m.k,1),st(:),v(:),n,m.N);
end
[back,res]=local_rbf_solve(pred,rhs,L,recompute,visc,dt);
assert(isfinite(res) && res<2e-9*(1+norm(rhs,inf)))
audit=struct('strong',strong,'level',level,'donor',donor,'depLevel',depLevel,...
    'sdep',sdep,'sstar',sstar,'inherit',inherit,'reselect',reselect,...
    'recompute',recompute,'moved',moved,'unresolved',unresolved,'rhs',rhs);
audit.localRows=J; audit.centers=centers; audit.fd=st; audit.weight=v;
audit.rejected=nnz(~usable);
end
