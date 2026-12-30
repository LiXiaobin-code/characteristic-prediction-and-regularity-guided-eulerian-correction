function [out,info]=surface_weak(m,q,work,owner,g0,g1,dt,visc,ext0,ext1)
I=find(work); n=numel(I); out=q;
info=struct('substeps',0,'cfl',0,'residual',0,'balance',0,'mixed',0);
if n==0, return; end
fv=owner(I)==5; dg=~fv; nd=n+2*nnz(dg);
dof=repmat((1:n)',1,3);
dof(dg,2:3)=n+reshape(1:2*nnz(dg),[],2);
id=zeros(m.M,1); id(I)=1:n;
x=zeros(nd,1); q0=q(I,:); q0(fv,:)=repmat(mean(q0(fv,:),2),1,3);
x(dof(:))=q0(:); area=m.area(I);
M=sparse(nd,nd); K=sparse(nd,nd);
for i=1:3
    for j=1:3
        M=M+sparse(dof(:,i),dof(:,j),area*((1+double(i==j))/12),nd,nd);
        if visc>0 && any(dg)
            z=area.*sum(m.grad(I,:,i).*m.grad(I,:,j),2);
            K=K+sparse(dof(dg,i),dof(dg,j),z(dg),nd,nd);
        end
    end
end
% Exterior traces supply the artificial boundary of the correction patch.
e=unique(m.edge(I,:)); wall=m.wall(e);
L=m.L(e); R=m.R(e);
flip=~work(1+mod(L-1,m.M)); tmp=L(flip); L(flip)=R(flip); R(flip)=tmp;
l=1+mod(L-1,m.M); r=1+mod(R-1,m.M);
inner=~wall & work(r); cut=~inner; artificial=cut & ~wall;
R(cut)=L(cut); right=r; right(cut)=l(cut);
a=m.a(e); b=m.b(e); tmp=a(flip); a(flip)=b(flip); b(flip)=tmp;
A=m.p(a,:); edge=m.p(b,:)-A; len=m.len(e);
[EL,FL,DL]=surface_traces(m,id,L,false,dof,nd);
[ER,FR,DR]=surface_traces(m,id,R,true,dof,nd);
ER(cut,:)=0; FR(cut,:)=0; DR(cut,:)=0;
leftFV=fv(id(l)); rightFV=fv(id(right));
both=~leftFV & ~rightFV; mixed=inner & xor(leftFV,rightFV);
info.mixed=nnz(mixed);
J0=EL-ER; J1=FL-FR;
wdiag=@(v) spdiags(v,0,numel(v),numel(v));
if visc>0
    h=min(m.area(l),m.area(right))./len;
    penalty=4*len./h;
    bothFV=inner & leftFV & rightFV;
    penalty(bothFV)=len(bothFV)./m.gap(e(bothFV));
    side=(cut & leftFV) | (mixed & leftFV);
    penalty(side)=len(side)./m.dist(L(side));
    side=mixed & rightFV;
    penalty(side)=len(side)./m.dist(R(side));
    assert(all(penalty>0))
    D=wdiag(double(both)./(1+double(inner)))*(DL-DR);
end
flux0=[g0(a),g0(b)]; flux1=[g1(a),g1(b)];
flux0(wall,:)=0; flux1(wall,:)=0;
boundaryFV=cut & leftFV;
flux0(boundaryFV,:)=repmat(mean(flux0(boundaryFV,:),2),1,2);
flux1(boundaryFV,:)=repmat(mean(flux1(boundaryFV,:),2),1,2);
tau=[.5-.5/sqrt(3),.5+.5/sqrt(3)]; weights=[.5 .5];
    stream=[1;-1;0]; mid=A+.5*edge;
    corr=4*((surface_map(mid,3)-mid)*stream);
linear=-edge*stream;
frozen=leftFV | rightFV;
nodes=m.t(I,:);
if nargin<9
    ext0=zeros(m.M,1); ext1=ext0;
    assert(~any(artificial))
end
limiterNodes=[nodes(:);a(cut);b(cut)];
outside=r(cut);
gOld=ext0(outside); gNew=ext1(outside);
gOld(wall(cut))=0; gNew(wall(cut))=0;
rates=zeros(n,1); b0=zeros(nd,1); b1=b0;
for k=1:2
    t=tau(k); w=weights(k);
        beta(:,k)=linear+(2*t-1)*corr;
    left{k}=(1-t)*EL+t*FL; rightTrace{k}=(1-t)*ER+t*FR;
    jump{k}=(1-t)*J0+t*J1;
    gStart(:,k)=flux0*[1-t;t]; gEnd(:,k)=flux1*[1-t;t];
    gStart(inner,k)=0; gEnd(inner,k)=0;
        speed=max(abs(8*roots([10 -15 0 1]).*(1-roots([10 -15 0 1]))./(5*roots([10 -15 0 1]).^2-2*roots([10 -15 0 1])+1).^2));
        vp=speed*max(beta(:,k),0); vm=speed*max(-beta(:,k),0);
    rates=rates+w*accumarray([id(l);id(r(inner))],[vp;vm(inner)],[n,1]);
    if visc>0
        J=jump{k}; DJ=wdiag(len)*D; PJ=wdiag(penalty)*J;
        K=K+w*(J'*PJ-J'*DJ-DJ'*J);
        b0=b0+w*(PJ-DJ)'*gStart(:,k); b1=b1+w*(PJ-DJ)'*gEnd(:,k);
    end
end
    % CFL also accounts for a change of sign inside a face.
    width=abs(corr); near=width>abs(linear);
    plus=max(linear,0); plus(near)=(width(near)+linear(near)).^2./(4*width(near));
    sampled=mean(max(beta,0),2);
    extra=speed*max(plus-sampled,0);
    rates=rates+accumarray([id(l);id(r(inner))],[extra;extra(inner)],[n,1]);
rate=max(rates./area); Msub=max(1,ceil(dt*rate/.30)); ds=dt/Msub;
info.substeps=Msub; info.cfl=rate*ds;
Aop=M+(visc*ds)*K;
% Same local matrix throughout all substeps of this correction. Keep
% the original GMRES branch outside the high-diffusion cyclide cases.
largeDiffusion=(m.kind==3 && visc>=1e-2 && ~(nd<90000));
useFactor=false;
if largeDiffusion
    % These assembly temporaries are not needed once K and the load are ready.
    clear EL ER FL FR DL DR J0 J1 J D DJ PJ
    setupClock=tic;
    asym=norm(Aop-Aop',inf);
    d=full(diag(Aop));
    if asym<=512*eps(norm(Aop,inf)) && all(d>0)
        try
            fac=decomposition((Aop+Aop')/2,'chol');
            useFactor=true;
        catch err
            warning('cyclide:factor','Sparse Cholesky unavailable, using original GMRES. %s',err.message)
        end
    end
    setupSeconds=toc(setupClock);
    solveSeconds=0; refine=0; fallback=0; relativeDefect=0;
end
if nd<90000 && visc>0
    asym=norm(Aop-Aop',inf);
    assert(asym<=512*eps(norm(Aop,inf)),'Asymmetric implicit matrix, defect %g.',asym)
    fac=decomposition((Aop+Aop')/2,'chol');
end
[B,wt]=triangle_rule; ids=I(dg); proj=dof(dg,:);
volume=zeros(numel(ids),3,size(B,1));
for k=1:size(B,1)
    if isempty(ids), break; end
    G=repmat(stream',numel(ids),1);
    if m.kind==3
        [present,position]=ismember(m.edge(ids,:),e);
        assert(all(present,'all'))
        for j=1:3
            u=mod(j,3)+1; v=mod(u,3)+1;
            G=G+corr(position(:,j)).*(B(k,u)*m.grad(ids,:,v)+B(k,v)*m.grad(ids,:,u));
        end
    end
    U=cross(m.normal(ids,:),G,2);
    for j=1:3
        volume(:,j,k)=wt(k)*area(dg).*sum(U.*m.grad(ids,:,j),2);
    end
end
for step=1:Msub
    t0=(step-1)/Msub; t1=step/Msub;
    x=vertex_limit(x,dof,dg,nodes,limiterNodes,m.N,(1-t0)*gOld+t0*gNew);
    startMass=M*x; stage=x; outflow=0;
    for rk=1:2
        load=zeros(nd,1);
        if ~isempty(ids)
            z=reshape(stage(proj),[],3);
            vol=zeros(nnz(dg),3);
            for k=1:size(B,1)
                value=z*B(k,:)';
                if m.kind==3, value=4*value.^2./(4*value.^2+(1-value).^2); end
                vol=vol+value.*volume(:,:,k);
            end
            load(proj(:))=vol(:);
        end
        theta=t0+(rk-1)*(t1-t0);
        for k=1:2
            ul=left{k}*stage; ur=rightTrace{k}*stage+(1-theta)*gStart(:,k)+theta*gEnd(:,k);
            f=edge_flux(ul,ur,beta(:,k),m.kind);
            if rk==1
                savedFlux(:,k)=f(frozen);
            else
                % Both sides of any FV face use the initial explicit flux.
                f(frozen)=savedFlux(:,k);
            end
            load=load-weights(k)*(jump{k}'*f);
            outflow=outflow+.5*weights(k)*sum(f(cut));
        end
        rateDof=zeros(nd,1); rateDof(1:n)=load(1:n)./area;
        y=load(proj);
        if ~isempty(ids)
            y=reshape(y,[],3);
            y=(12*y-3*sum(y,2))./area(dg);
            rateDof(proj(:))=y(:);
        end
        if rk==1
            stage=x+ds*rateDof; explicitFV=stage(find(fv));
        else
            stage=.5*(x+stage+ds*rateDof);
            stage(find(fv))=explicitFV;
        end
        stage=vertex_limit(stage,dof,dg,nodes,limiterNodes,m.N,(1-t1)*gOld+t1*gNew);
    end
    % Coupled SIPDG and orthogonal two-point FV diffusion, backward Euler.
    forcing=(1-t1)*b0+t1*b1;
    rhs=M*stage+(visc*ds)*forcing;
    if visc==0
        x=stage;
    elseif nd<90000
        x=fac\rhs;
    elseif largeDiffusion && useFactor
        solveClock=tic;
        x=fac\rhs;
        % Verify against the original unsymmetrized operator, in the norm
        % of the original diagonal left preconditioner, with the same tolerance.
        defect=Aop*x-rhs;
        target=5e-14*norm(rhs./d);
        if norm(defect./d)>target
            x=x-fac\defect;
            defect=Aop*x-rhs;
            refine=refine+1;
        end
        if ~all(isfinite(defect)) || norm(defect./d)>target || norm(defect,inf)>=1e-9*(1+norm(rhs,inf))
            x=surface_solve(Aop,rhs,stage);
            defect=Aop*x-rhs;
            fallback=fallback+1;
        end
        relativeDefect=max(relativeDefect,norm(defect./d)/max(norm(rhs./d),realmin));
        solveSeconds=solveSeconds+toc(solveClock);
    else
        if largeDiffusion, solveClock=tic; end
        x=surface_solve(Aop,rhs,stage);
        if largeDiffusion
            fallback=fallback+1; solveSeconds=solveSeconds+toc(solveClock);
        end
    end
    if ~(largeDiffusion && useFactor), defect=Aop*x-rhs; end
    info.residual=max(info.residual,norm(defect,inf));
    change=sum(M*x-startMass);
    info.balance=max(info.balance,abs(change+ds*(outflow+visc*sum(K*x-forcing))));
    assert(all(isfinite(x)) && norm(defect,inf)<1e-9*(1+norm(rhs,inf)))
    x=vertex_limit(x,dof,dg,nodes,limiterNodes,m.N,(1-t1)*gOld+t1*gNew);
end
if largeDiffusion
    fprintf('SIPDG nd=%d factor=%d setup=%.3fs rhsSolve=%.3fs substeps=%d refined=%d GMRES=%d maxRel=%.3g\n',...
        nd,useFactor,setupSeconds,solveSeconds,Msub,refine,fallback,relativeDefect)
end
out(I,:)=reshape(x(dof),n,3);
end

function x=vertex_limit(x,dof,dg,nodes,idx,N,g)
% Scale each independent P1 slope about its mean, leaving FV means untouched.
if ~any(dg), return; end
v=reshape(x(dof),size(dof));
q=mean(v,2); data=[q;q;q;g;g];
lo=accumarray(idx,data,[N 1],@min); hi=accumarray(idx,data,[N 1],@max);
diff=v(dg,:)-q(dg); t=nodes(dg,:);
bounds=reshape(hi(t),[],3)-q(dg); lower=reshape(lo(t),[],3)-q(dg); bounds(diff<0)=lower(diff<0);
ratio=ones(size(diff)); sel=diff~=0; ratio(sel)=bounds(sel)./diff(sel);
alpha=max(0,min(1,min(ratio,[],2)));
val=q(dg)+alpha.*diff;
ix=dof(dg,:); x(ix(:))=val(:);
end
