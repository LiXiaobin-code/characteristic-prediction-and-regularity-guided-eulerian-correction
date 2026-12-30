%% Global P0 method with Rusanov fluxes
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
N=4000; dt=1e-3; T=6; epsilon=1e-8;
cfg=bg_geometry(N,dt,T,epsilon);
id=(1:N)'; steps=round(T/dt);
recordSteps=0:10:steps;

left=circshift(id,1); right=circshift(id,-1);
h=cfg.chord;
M=ceil(1.3*dt/(.30*min(h))); ds=dt/M;
initial=bg_initial(cfg,id);
q=initial(:,1);
a=2./(h+h(right));
K=sparse([id;id;id],[left;id;right],[-a(left);a(left)+a;-a],N,N);
A=spdiags(h,0,N,N)+epsilon*ds*K;
solve=decomposition(A,'chol');
trajectory=nan(N,numel(recordSteps));
trajectory(:,1)=q;
for step=1:steps
    for j=1:M
        assert(max(abs(q))*ds/min(h)<=.30,'CFL exceeded at step %d.',step)
        F=bg_flux(q,q(right));
        rhs=h.*q+ds*(F(left)-F);
        q=solve\rhs;
    end
    if mod(step,10)==0, trajectory(:,1+step/10)=q; end
end
save(fullfile(out,'fv.mat'),'trajectory','recordSteps','N','dt','epsilon','T')
