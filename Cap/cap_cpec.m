%% Compression on the upper half of the ellipsoid
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
epsilon=1e-8; dt=.01; T=.5;
frames=round([0 .2 .3 .5]/dt);
delta=.2; cdiff=3;
m=surface_mesh(root,2);
m=orthogonal_centers(m);
m.shiftFraction=.3; m.supportMin=3;
m.delta=delta; m.nuLib=[4 3 2 1.5]; m.delta_s=.5; m.delta0=.1;
m.cacheCardinal=true;
m=surface_stencils(m,root);
m=surface_operators(m,root);
assert(m.N==150109 && m.M==298887 && nnz(m.bd)==1329)
m.qInitial=cap_initial_projection(m);

%% Stream function on vertices and edge midpoints
m.streamVertex=cap_stream(m.p,delta);
mid=(m.p(m.a,:)+m.p(m.b,:))/2;
m.streamBubble=4*(cap_stream(mid,delta)-.5*(m.streamVertex(m.a)+m.streamVertex(m.b)));
assert(all(m.streamVertex(m.bd)==0) && all(m.streamBubble(m.wall)==0))
% b = grad(Psi) x n has magnitude bounded by 2.
amax=2;
radius=m.coreRadius+amax*dt+cdiff*sqrt(epsilon*dt);
[m.foot,m.face,m.bary,m.near,m.factor]=surface_feet(m,zeros(m.N,1),dt);
row=repmat((1:m.N)',m.k,1);
L=sparse(row,m.fd(:),reshape(m.W(:,:,1),[],1),m.N,m.N);
A=speye(m.N)-dt*epsilon*spdiags(double(~m.bd),0,m.N,m.N)*L;
solve=decomposition(A,'lu');
old=surface_start(m,dt);
step=0; q=old.q; owner=old.owner;
save(fullfile(out,'step000.mat'),'q','owner','step','dt','epsilon')

for step=1:round(T/dt)
    %% Prediction and partition
    rhs=old.rhs; rhs(m.bd)=0;
    pred=solve\rhs;
    if old.initial
        rawOld=old.raw;
    else
        rawOld=surface_regularity(old.node,m.cache);
    end
    [raw,s,chosen]=surface_detect(m,pred);
    owner=surface_partition(m,s);
    support=[];
    memo=struct('level',zeros(m.N,1),'pos',zeros(m.N,1),'weight',[]);

    %% The detector and the shifted derivative use the same centre.
    for pass=1:m.M+1
        [support,bad]=cap_support(m,owner,support);
        if any(bad), owner(bad)=4; continue, end
        core=owner~=1;
        [back,orderInfo,~,memo]=surface_adapt(m,old,owner,rawOld,raw,s,chosen, ...
            pred,rhs,dt,epsilon,memo);
        order=orderInfo.level; order(~orderInfo.strong)=0;
        level=max(order(m.t),[],2); level(core | level==0)=1;
        next=struct('q',old.q,'u',back,'node',old.node,'owner',owner, ...
            'level',level,'initial',false,'order',order,'moved',orderInfo.moved);
        [next,bad]=surface_ready(m,next,dt,support);
        if ~any(bad), break, end
        owner(bad)=4;
    end
    assert(~any(bad),'Support closure failed at step %d.',step)

    %% Restart the local problem from the old independent traces
    work=surface_patch(m,old,core,rawOld,raw,radius);
    [work,ext0,ext1]=exterior_traces(m,old,core,rawOld,raw,pred,work);
    start=old.proj;
    weak=old.owner~=1;
    start(weak,:)=old.q(weak,:);
    [local,info]=surface_weak(m,start,work,owner,old.u,pred,dt,epsilon,ext0,ext1);
    q=surface_accept(m.t,back,local,core,work);
    next.q=q; next.node=surface_nodal(m,q);
    next.proj(core,:)=q(core,:);
    I=core(m.face);
    next.rhs(I)=m.factor(I).*sum(q(m.face(I),:).*m.bary(I,:),2);
    old=next;
    assert(all(isfinite(q),'all') && all(old.rhs(m.bd)==0) && info.cfl<=.30+1e-12)
    if ismember(step,frames)
        save(fullfile(out,sprintf('step%03d.mat',step)),'step','dt','epsilon','q','owner')
        fprintf('t = %.2f    mass = %.12g\n',step*dt,m.area'*mean(q,2))
    end
end
