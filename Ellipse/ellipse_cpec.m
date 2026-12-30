%% Viscous Burgers equation on the ellipse
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
N=4000; dt=1e-3; T=6; epsilon=1e-8;
cfg=bg_geometry(N,dt,T,epsilon);
id=(1:N)'; steps=round(T/dt);
recordSteps=0:10:steps;

delta_s=.5; delta0=.1;
nuLib=cfg.nuLib; K=numel(nuLib);
% Stencils are fixed. Only the choice of row changes in time.
tableFile=fullfile(out,'operators.mat');
if isfile(tableFile)
    load(tableFile,'S','Q','A','X','alpha')
    assert(isequal(X,cfg.X) && alpha==cfg.alpha && S.alpha==cfg.detAlpha)
else
    [S,Q]=bg_spectrum(cfg);
    A=bg_basis(cfg);
    X=cfg.X; alpha=cfg.alpha;
    save(tableFile,'A','S','Q','X','alpha','-v7.3')
end
cfg.spec=bg_search_table(S,Q);
cfg.good=A.good;
Lref=bg_laplacian(cfg,A,ones(N,1),cfg.orig);
B=speye(N)-epsilon*dt*Lref;
solve=decomposition(B,'lu');

%% The DG slope is independent of the mean. The FV slope is zero.
q=1+.3*cfg.X(:,2);
raw0=bg_detect(q,cfg);
[owner,shift]=bg_choose(raw0,cfg);
weak=find(owner>K); modes=nan(N,2);
if ~isempty(weak)
    modes(weak,:)=bg_initial(cfg,weak);
    modes(owner==K+2,2)=0; q(weak)=modes(weak,1);
    raw0=bg_detect(q,cfg);
end
old=struct('values',q,'owner',owner,'modes',modes,'blocks',bg_blocks(owner,shift,cfg));
trajectory=nan(N,numel(recordSteps));
trajectory(:,1)=q;

for step=1:steps
    %% Backtrack once and keep the same foot throughout this step
    [rhs0,~,~,~,~,~,donor,foot]=bg_feet(old,cfg,A);
    pred=solve\rhs0;
    if step>1, raw0=bg_detect(old.values,cfg); end
    raw=bg_detect(pred,cfg);
    [owner,shift,~,s,starts]=bg_choose(raw,cfg);
    strong=owner<=K; core=~strong;
    previous=old.owner(donor);
    previous(previous>K)=0;

    %% Kernel selection and local backward Euler solve
    [rhs,level,~,~,redo,missing]=bg_dual_feet(old,cfg,A,foot,rhs0, ...
        previous,raw0(donor),s,strong,nuLib,delta_s,delta0,starts);
    assert(~any(missing),'Unresolved regularity at step %d.',step)
    owner(strong)=level(strong);
    L=[];
    if any(redo), L=bg_laplacian(cfg,A,owner,starts,find(redo)); end
    [q,res]=local_rbf_solve(pred,rhs,L,redo,epsilon,dt);
    assert(max(res,norm(B*pred-rhs0,inf))<2e-12,'Implicit solve at step %d.',step)

    %% Local Eulerian correction with old and predicted boundary traces
    weak=old.owner>K;
    speed=max([1.3; abs(old.values); abs(pred); sum(abs(old.modes(weak,:)),2)]);
    radius=cfg.h/2+speed*dt+3*sqrt(epsilon*dt);
    cfg.substeps=ceil(speed*dt/(.30*min(cfg.chord)));
    [work,bc]=bg_patch(old,pred,core,raw0,raw,radius,cfg,A);
    modes=nan(N,2);
    if any(work)
        local=old; local.modes=bg_project(old,find(work),cfg,A);
        patchValues=bg_weak(local,bc,work,owner,cfg);
        modes(core,:)=patchValues(core(work),:);
        q(core)=modes(core,1);
    end
    assert(all(isfinite(q)) && all(modes(owner==K+2,2)==0))
    old=struct('values',q,'owner',owner,'modes',modes,'blocks',bg_blocks(owner,shift,cfg));
    if mod(step,10)==0, trajectory(:,1+step/10)=q; end
end
save(fullfile(out,'cpec.mat'),'trajectory','recordSteps','N','dt','epsilon','T')
