%% Buckley-Leverett transport on the Dupin cyclide
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
dt=1/130; T=4; times=1:T;
epsilon=[1e-2 1e-5 1e-10 0];
tags={'1em2','1em5','1em10','0'};
cdiff=3;
m=surface_mesh(root,3);
m=orthogonal_centers(m);
m.shiftFraction=.5;
m.nuLib=[4 3 2 1.5]; m.delta_s=.5; m.delta0=.1;
m.cacheCardinal=true; m.cacheStationary=true; m.checkFast=false;
m=surface_stencils(m,root);
alpha=m.cache.alpha;
assert(~m.cache.refineThresholds && numel(m.nuLib)==4)
m=surface_operators(m,root);
assert(m.N==529464 && m.M==1058928)
% P1 moments of the discontinuous datum on the original triangles.
data=load(fullfile(root,'mesh','projection.mat'));
m.qInitial=data.q0;
row=repmat((1:m.N)',m.k,1);
L=sparse(row,m.fd(:),reshape(m.W(:,:,1),[],1),m.N,m.N);

% |n x (1,-1,0)| <= sqrt(2). Critical points of f' solve 10z^3-15z^2+1=0.
z=roots([10 -15 0 1]);
amax=sqrt(2)*max(abs(8*z.*(1-z)./(5*z.^2-2*z+1).^2));
for j=1:numel(epsilon)
    viscosity=epsilon(j);
    radius=m.coreRadius+amax*dt+cdiff*sqrt(viscosity*dt);
    A=speye(m.N)-dt*viscosity*L;
    checkpoint=fullfile(out,['restart_' tags{j} '.mat']);
    signature=[dt T viscosity m.N m.M alpha m.cache.refineThresholds m.nuLib m.delta_s m.delta0 cdiff];
    if isfile(checkpoint)
        D=load(checkpoint);
        assert(isequal(D.signature,signature),'Checkpoint parameters differ.')
        old=D.old; first=D.step+1;
        clear D
    else
        old=surface_start(m,dt); first=1;
    end
    for step=first:round(T/dt)
        %% Predict on the surface and test the regularity at both times
        rhs=old.rhs;
        if viscosity>0
            pred=surface_solve(A,rhs,old.u);
        else
            pred=rhs;
        end
        if old.initial
            rawOld=old.raw;
        else
            rawOld=surface_regularity(old.node,m.cache);
        end
        [raw,s]=surface_detect(m,pred);
        owner=surface_partition(m,s);
        start=old.proj;
        weak=old.owner~=1; start(weak,:)=old.q(weak,:);
        support=[]; balls=[];

        %% A failed strong stencil enlarges the DG core before acceptance
        for pass=1:64
            [support,bad]=dupin_support(m,owner,support);
            if any(bad), owner(bad)=4; continue, end
            core=owner~=1;
            [back,orderInfo]=surface_adapt(m,old,owner,rawOld,raw,s,pred,rhs,dt,viscosity);
            order=orderInfo.level; order(~orderInfo.strong)=0;
            level=max(order(m.t),[],2); level(core | level==0)=1;
            [work,balls]=surface_patch(m,old,core,rawOld,raw,radius,balls);
            [work,ext0,ext1]=exterior_traces(m,old,core,rawOld,raw,pred,work);
            [local,info]=surface_weak(m,start,work,owner,old.u,pred,dt,viscosity,ext0,ext1);
            q=surface_accept(m.t,back,local,core,work);
            next=struct('q',q,'u',back,'node',surface_nodal(m,q),'owner',owner, ...
                'level',level,'initial',false,'order',order,'moved',orderInfo.moved);
            [next,bad]=surface_ready(m,next,dt,support);
            if ~any(bad), break, end
            owner(bad)=4;
        end
        assert(~any(bad),'Support closure failed for epsilon=%g at step %d.',viscosity,step)
        old=next;
        assert(all(isfinite(q),'all') && info.cfl<=.30+1e-12)
        frame=find(step==round(times/dt));
        if ~isempty(frame)
            % Store independent traces on the core and the full patch mask.
            u=old.u; traces=old.q(core,:);
            name=sprintf('eps_%s_t%d.mat',tags{j},times(frame));
            save(fullfile(out,name),'step','dt','viscosity','alpha','u','owner','traces','work')
            fprintf('epsilon = %g   t = %g   mass = %.12g\n',viscosity,step*dt,m.area'*mean(q,2))
        end
        if mod(step,20)==0 || ~isempty(frame)
            tmp=[tempname(out) '.mat'];
            save(tmp,'step','signature','old','-v7.3')
            movefile(tmp,checkpoint,'f')
        end
    end
end
