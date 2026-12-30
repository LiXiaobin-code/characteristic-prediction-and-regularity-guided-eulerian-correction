function cfg=bg_geometry(N,dt,T,epsilon)
% Uniform arclength cells. Each RBF site is the intrinsic centre of its cell.
k=20; a=2; b=1;
t=linspace(0,2*pi,16385)';
j=(1:7)'; off=j./sqrt(4*j.^2-1);
[V,D]=eig(diag(off,1)+diag(off,-1));
z=(t(1:end-1)+t(2:end))/2+diff(t)/2.*diag(D)';
arc=[0;cumsum((diff(t)/2).*(hypot(a*sin(z),b*cos(z))*(2*V(1,:).^2)'))];
L=arc(end); h=L/N;
geo=struct('a',a,'b',b,'length',L,'to_theta',spline(arc*(2*pi/L),t), ...
    'to_phase',spline(t,arc*(2*pi/L)),'phase_speed',L/(2*pi));
s=((1:N)'-.5)*h;
ang=ppval(geo.to_theta,(2*pi/L)*s);
edges=ppval(geo.to_theta,(0:N)'*(2*pi/N));
X=[a*cos(ang),b*sin(ang)];
chord=hypot(a*diff(cos(edges)),b*diff(sin(edges)));
tau=[-a*sin(ang),b*cos(ang)]; tau=tau./vecnorm(tau,2,2);
cfg=struct('N',N,'k',k,'L',L,'geo',geo,'h',h,'s',s,'X',X,'theta',ang,'tau',tau, ...
    'chord',chord,'epsilon',epsilon,'T',T,'dt',dt,'alpha',.05/h);
cfg.geo.edgeXY=[a*cos(edges),b*sin(edges)];
% Even stencil about the site. Keep the nearer of the two outer chord neighbours.
half=k/2;
left=vecnorm(X-circshift(X,half),2,2);
right=vecnorm(X-circshift(X,-half),2,2);
cfg.orig=-half+double(right<left);
cfg.idx=1+mod((0:N-1)'+cfg.orig+(0:k-1),N);
% Separate caps in whole cells. Only the detector uses half the chord radius.
R=min(left,right);
detectCap=ceil((1/2)*R/h);
footCap=ceil((3/4)*R/h);
assert(all(detectCap==detectCap(1)) && all(footCap==footCap(1)) && abs(L-9.68844822054768)<1e-10)
cfg.maxShift=detectCap(1);     % bg_choose only
cfg.footRadius=footCap(1);     % both bounds in bg_old_value
cfg.nuLib=[4 3.5 3 2.5];
cfg.K=numel(cfg.nuLib);
cfg.detScale=.025;
near=vecnorm(X-circshift(X,1),2,2);
cfg.detAlpha=cfg.detScale/median(min(near,circshift(near,-1)));
cfg.defaultScore=5.1;
cfg.supportMin=3;
end
