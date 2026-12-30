%% Fixed order RBF-FD. Assemble and factor the implicit matrix at 40 digits.
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
N=4000; dt=1e-3; T=6; epsilon=1e-8;
cfg=bg_geometry(N,dt,T,epsilon);
id=(1:N)'; steps=round(T/dt);
recordSteps=0:10:steps;

digits0=mp.Digits(); threads0=mp.NumberOfThreads();
mp.Digits(40); mp.NumberOfThreads(1)
k=cfg.k; op=cell(2,1); lap=mp(zeros(N,k));
for side=1:2
    first=side-1-k/2;
    [op{side},row]=ellipse_mp_rows(cfg,first);
    take=cfg.orig==first;
    lap(take,:)=row(take,:);
end
I=repmat(id,1,k); J=cfg.idx;
L=sparse(I(:),J(:),lap(:),N,N)/mp(cfg.h)^2;
A=mp(speye(N))-mp(epsilon)*mp(dt)*L;
[lo,up,perm,col]=lu(A);
q=1+.3*cfg.X(:,2);
trajectory=nan(N,numel(recordSteps));
trajectory(:,1)=q;
for step=1:steps
    [ib,d,t,n]=bg_cp_stage(cfg.X-dt*(q.*cfg.tau),q,cfg);
    rhs=mp(centre_value(q,cfg,op,ib,d,t,n));
    v=col*(up\(lo\(perm*rhs)));
    q=double(v);
    assert(double(norm(A*v-rhs,inf))<1e-29,'Implicit solve at step %d.',step)
    if mod(step,10)==0, trajectory(:,1+step/10)=q; end
end
mp.Digits(digits0); mp.NumberOfThreads(threads0)
save(fullfile(out,'rbffd.mat'),'trajectory','recordSteps','N','dt','epsilon','T')
