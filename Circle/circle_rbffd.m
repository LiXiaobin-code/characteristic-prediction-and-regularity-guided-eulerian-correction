%% Fixed order RBF-FD with a projected Euler foot
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
N=20000; h=2*pi/N;
steps=600; dt=2*pi/steps;
k=2:.5:14;
turns=[1 10];

W=load(fullfile(root,'tables','nu4.mat'));
id=(1:N)'; first=double(W.starts(:));
foot=-atan(dt)/h; donor=1+mod(id-1+round(foot),N);
assert(abs(W.foot-foot)<1e-12 && W.nu==4 && W.kappaH==.05)
J=1+mod(id-1+first+(0:19),N);
L=sparse(repmat(id,20,1),J(:),reshape(W.lap(-first+1,:),[],1),N,N)/h^2;
% The fractional displacement is negative. Reflect the positive-foot stencil.
offset=(0:19)-9;
I=1+mod(donor-1-offset,N);
u0=shu_profile((id-.5)*h);
U=nan(2*N,numel(k),numel(turns));
for j=1:numel(k)
    epsilon=10^(-k(j));
    A=speye(N)-epsilon*dt*L;
    solve=decomposition(A,'lu'); u=u0;
    for step=1:steps*turns(end)
        uc=u(donor);
        rhs=uc+(u(I)-uc)*W.footWeights(:);
        u=solve\rhs;
        frame=find(step==steps*turns);
        if ~isempty(frame)
            left=1+mod(id-1-offset,N);
            right=1+mod(id-1+offset,N);
            pair=u+[(u(left)-u)*W.quarterWeights(:),(u(right)-u)*W.quarterWeights(:)];
            U(:,j,frame)=reshape(pair.',[],1);
        end
    end
end
save_circle(out,'rbffd',k,turns,U)
