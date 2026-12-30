function [R,lapMP,report]=ellipse_mp_rows(cfg,start)
% Factor the 20-point cubic-augmented Matérn system at 40 digits.
% The same tail and polynomial elimination as bg_system keep the RHS stable.
N=cfg.N; k=cfg.k; id=(1:N)'; assert(k==20 && abs(cfg.h*cfg.alpha-.05)<1e-14);
R=bg_system(cfg,id,start,k,4);
assert(mp.Digits()>=40)
unit=mp(eye(k+4,k)); scale=mp('0.025')^2;
fac=(64*scale)^4/144;
p1=-scale/(3*fac); p2=-scale*p1/4; p3=-scale*p2/3;
C=mp(zeros(11)); C(1,1)=-2*p1; C(2,2)=6*p2; C(3,3)=8*p2; C(1,4)=-4*p2; C(4,1)=-4*p2;
J=zeros(11); J(6,2)=3; J(7,1)=-6; J(8,3)=24; J(9,2)=12;
D=zeros(1,11); D([5 4 10 11])=[-36 -12 -24 -8];
C=C+p3*mp(J+J'+diag(D));
b0=mp(zeros(4)); poly=[mp(0);mp(0);mp(2)/49;mp(0)];
lapMP=mp(zeros(N,k)); rows=R.row;
[ii,jj]=find(tril(true(k),-1)); pair=sub2ind([k,k],ii,jj);
modes=mp(ones(k,1)); err=0; moment=0; block=100;
timer=tic;
for a=1:block:N
    ids=a:min(a+block-1,N); m=numel(ids);
    t=mp(reshape(R.t(:,:,ids),k,m)); n=mp(reshape(R.n(:,:,ids),k,m));
    f=mp(reshape(R.f(:,:,ids),1,m)); g=mp(reshape(R.g(:,:,ids),1,m));
    d2=(t(ii,:)-t(jj,:)).^2+(n(ii,:)-n(jj,:)).^2;
    V=tail40(d2); [~,d,dd]=tail40(t.^2+n.^2);
    lap=4*t.^2.*dd+2*(1-2*(modes*f).*n).*d;
    radius=t.^2+n.^2; ft=modes*f.*t.^2; z=t/7;
    B=[n-ft-ft.*(modes*g).*t;n.^2;t.*(n-ft);radius.*n;t.*n.^2;radius.^2;radius.^2.*n;...
        radius.*t.*n;radius.*n.^2;n.*t.^2;n.^3];
    P=[mp(ones(k,m));z;z.^2;z.^3];
    G=mp(zeros(k,k)); accum=mp(zeros(k,m));
    for b=1:m
        i=ids(b);
        G(pair)=V(:,b);
        B0=reshape(B(:,b),k,11); P0=reshape(P(:,b),k,4);
        F0=B0*C;
        A=[G+G'+F0*B0',P0;P0',b0];
        U=A\unit;
        if b==1
            err=max(err,double(max(abs(A*U-unit),[],'all')));
            moment=max(moment,double(max(abs(P0'*U(1:k,:)),[],'all')));
        end
        rows(:,:,i)=double(U'); R.F(:,:,i)=double(F0);
        accum(:,b)=U'*[lap(:,b);poly];
    end
    lapMP(ids,:)=accum';
    if a==1 || mod(ids(end),500)==0
        fprintf('MP_ROWS start=%d built=%d/%d elapsed=%.3fs residual=%.3g\n',start,ids(end),N,toc(timer),err)
    end
end
R.row=rows; changed=max(abs(reshape(R.lap,k,N)'-double(lapMP)),[],'all');
R.lap=reshape(double(lapMP)',k,1,[]);
report=[start err moment changed toc(timer)];
assert(err<1e-21 && moment<1e-21 && changed<1e-6 && max(sum(abs(double(lapMP)),2))<80)
end

function [v,d1,d2]=tail40(r)
% Integer Matérn expansion, evaluated at 40 digits. Coincident limits are zero.
persistent A B
if isempty(A)
    e=mp('0.57721566490153286060651209008240243104215933594');
    h=mp(zeros(1,27)); A=mp(ones(1,22)); B=A;
    for j=1:26, h(j+1)=h(j)+mp(1)/j; end
    for j=0:21
        if j>0, A(j+1)=A(j)/(j*(j+4)); end
        B(j+1)=A(j+1)*(h(j+1)+h(j+5)-2*e);
    end
end
y=mp('0.000625')*r; hit=(r==0); y(hit)=1; ell=log(y); y(hit)=0;
u=r/64; v=mp(zeros(size(y))); d1=v; d2=v;
for j=22:-1:1
    f=B(j)-A(j)*ell; v=v.*y+f;
    if nargout>1
        p=j+3;
        d1=d1.*y+(p*f-A(j));
        d2=d2.*y+(p*(p-1)*f-(2*p-1)*A(j));
    end
end
v=u.^4.*v;
if nargout>1, d1=u.^3.*d1/64; d2=u.^2.*d2/4096; end
end
