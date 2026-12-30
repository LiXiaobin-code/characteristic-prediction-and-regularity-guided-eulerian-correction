%% Jiang-Shu transport on the unit circle
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
N=20000; h=2*pi/N;
steps=600; dt=2*pi/steps;
k=2:.5:14;
turns=[1 10];

delta_s=.5; delta0=.1;
cfg=shu_tables(root,N,dt);
cfg.defaultScore=5.1;
[~,~,~,limits]=classify_s([]);
cfg.cutoffs=[limits 3 4 5];
cfg.preferRadius=0;
cfg.accel=double(exist('native20_mex','file')==3);
cfg.fastFeet=exist('feet20_mex','file')==3;
cfg.fastWeak=exist('weak20_mex','file')==3;
assert(abs(cfg.spec.kappa-.045/cfg.chord)<1e-12)
nuLib=double(cfg.W.orders(:)'); K=numel(nuLib);
id=(1:N)'; donor=1+mod(id-1+cfg.donor,N);
Lref=shu_laplacian(cfg.orig,ones(N,1),cfg);
U=nan(2*N,numel(k),numel(turns));

for j=1:numel(k)
    epsilon=10^(-k(j));
    cfg.epsilon=epsilon;
    radius=2*sin(h/4)+dt+3*sqrt(epsilon*dt);
    pad=ceil(2*asin(min(1,radius/2))/h-.5)+1;
    A=speye(N)-epsilon*dt*Lref;
    solve=decomposition(A,'lu');
    [old,raw0]=shu_start(cfg);

    for step=1:steps*turns(end)
        %% Reference prediction from the accepted representation
        [rhs0,width,~,offset]=shu_feet(old,cfg);
        pred=solve\rhs0;
        if step>1, raw0=shu_detect(old.values,cfg); end
        raw=shu_detect(pred,cfg);
        [s,starts,shift,owner]=shu_choose(raw,cfg);
        strong=owner<=K; core=~strong;
        starts(core)=cfg.orig(core); shift(core)=0;

        %% Match each target to its old donor before choosing a kernel
        previous=old.owner(donor);
        previous(previous>K)=0;
        usable=cfg.good(:,1-starts).';
        I=previous>0; n=width(I);
        col=4*(n-1)+80*(n-1+offset(I))+1600*4+(1:K);
        wn=cfg.weightNorm(col);
        usable(I,:)=usable(I,:) & isfinite(wn) & wn>0 & wn<10;
        [level,~,~,redo,missing]=dual_order(raw0(donor),s,previous,strong, ...
            nuLib,2,delta_s,delta0,usable);
        assert(~any(missing),'Unresolved regularity at k=%g, step %d.',k(j),step)
        owner(strong)=level(strong);
        J=find(redo); rhs=rhs0; L=[];
        if ~isempty(J)
            rhs(J)=shu_feet(old,cfg,J,level(J));
            L=shu_laplacian(starts,level,cfg,J);
        end
        u=local_rbf_solve(pred,rhs,L,redo,epsilon,dt);

        %% The buffer supplies traces. Only the core receives the weak update.
        [work,bc]=shu_patch(old,pred,core,raw0,raw,pad,cfg);
        modes=nan(N,2);
        if any(work)
            local=old;
            local.modes=shu_evaluate(old.values,old.owner,old.blocks,old.modes, ...
                find(work & old.owner<=K),cfg,0);
            q=shu_weak(local,bc,work,owner,cfg);
            modes(core,:)=q(core(work),:);
            u(core)=modes(core,1);
        end
        assert(all(isfinite(u)) && all(modes(owner==K+2,2)==0))
        old=struct('values',u,'modes',modes,'owner',owner, ...
            'blocks',shu_blocks(owner,starts,shift));
        frame=find(step==steps*turns);
        if ~isempty(frame)
            [~,sample]=shu_evaluate(u,owner,old.blocks,modes,id,cfg,3);
            U(:,j,frame)=reshape(sample.',[],1);
        end
    end
    fprintf('CPEC  k = %g   DG = %d   FV = %d\n',k(j),nnz(owner==K+1),nnz(owner==K+2))
end
save_circle(out,'cpec',k,turns,U)
