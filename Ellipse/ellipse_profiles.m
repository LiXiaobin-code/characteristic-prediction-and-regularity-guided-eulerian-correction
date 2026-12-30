%% Cole-Hopf reference and L2 errors on the moving complement of the shock band
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
N=4000; dt=1e-3; T=6; epsilon=1e-8;
cfg=bg_geometry(N,dt,T,epsilon);
id=(1:N)'; steps=round(T/dt);
recordSteps=0:10:steps;

L=cfg.L; s=cfg.s; h=L/N; t=recordSteps(:)*dt;
times=[3.6 6]; frames=round(times/(10*dt))+1;
E=zeros(numel(t),3); U=zeros(N,2,4);
sol=zeros(N,numel(t),3);
methods={'rbffd','fv','cpec'};
for m=1:3
    D=load(fullfile(out,[methods{m} '.mat']));
    assert(isequal(D.recordSteps,recordSteps) && D.dt==dt && D.epsilon==epsilon && D.N==N)
    sol(:,:,m)=D.trajectory;
    U(:,:,m)=D.trajectory(:,frames);
end
for j=1:numel(t)
    ref=bg_reference(s,t(j),cfg,48);
    front=mod(L/2+t(j),L);
    distance=abs(mod(s-front+L/2,L)-L/2);
    keep=distance>10*h;
    for m=1:3
        du=sol(keep,j,m)-ref(keep);
        E(j,m)=sqrt(h*sum(du.^2));
    end
    whichFrame=find(frames==j);
    if ~isempty(whichFrame), U(:,whichFrame,4)=ref; end
end
save(fullfile(out,'burgers.mat'),'t','times','s','L','U','E')
