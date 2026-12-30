%% Periodic P0 finite volumes
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'computed');
if ~isfolder(out), mkdir(out), end
N=20000; h=2*pi/N;
steps=600; dt=2*pi/steps;
k=2:.5:14;
turns=[1 10];

hc=2*sin(h/2);
M=ceil(dt/(.30*hc));
ds=dt/M; c=ds/hc;
modes=shu_initial(N,true); q0=modes(:,1);
omega=h*[0:N/2 -N/2+1:-1]';
U=nan(2*N,numel(k),numel(turns));
for j=1:numel(k)
    epsilon=10^(-k(j)); mu=epsilon*ds/hc^2;
    % Fourier symbol of M upwind / backward Euler substeps.
    % g = (1-c+c*exp(-i*omega))/(1+4*mu*sin(omega/2)^2)
    s2=sin(omega/2).^2;
    mag=.5*log1p(-4*c*(1-c)*s2)-log1p(4*mu*s2);
    phase=atan2(-c*sin(omega),1-2*c*s2);
    phase(N/2+1)=0;
    G=exp(M*(mag+1i*phase));
    q=q0;
    for turn=1:turns(end)
        qhat=fft(q);
        for step=1:steps
            qhat=G.*qhat;
        end
        q=ifft(qhat,'symmetric');
        frame=find(turns==turn);
        if ~isempty(frame), U(:,j,frame)=repelem(q,2); end
    end
end
save_circle(out,'fv',k,turns,U)
