function [rhs,level,inherit,reselect,recompute,unresolved,log]=bg_dual_feet(...
    old,c,A,foot,rhsRef,depLevel,sdep,sstar,strong,nuLib,delta_s,delta0,starts)
% A.good(i,ell,1-a) certifies the shifted row with actual first offset a.
% Test weights at the old foot on demand, without moving that foot.
assert(isequal(nuLib,[4 3.5 3 2.5]) && isequal(c.nuLib,nuLib))
a=double(starts(:)); a(~strong)=0;
assert(all(a>=1-c.k & a<=0 & a==fix(a)))
idx=(1:c.N)'+c.N*((0:c.K-1)-c.K*a);
usable=logical(A.good(idx)); rhs=rhsRef; rejected=0;
for pass=1:numel(nuLib)
    [level,inherit,reselect,recompute,unresolved]=dual_order(...
        sdep,sstar,depLevel,strong,nuLib,2,delta_s,delta0,usable);
    J=find(recompute);
    if isempty(J)
        widths=[]; starts=[]; extr=[]; wn=0;
    else
        [v,widths,extr,wn,valid,starts]=bg_old_value(old,c,A,...
            foot.donor(J),foot.d(J),foot.t(J),foot.n(J),level(J));
        if ~all(valid)
            bad=J(~valid);
            usable(bad+c.N*(level(bad)-1))=false;
            rejected=rejected+numel(bad);
            continue
        end
        weak=depLevel(J)==0;
        assert(isequal(v(weak),rhsRef(J(weak))) && all(widths(weak)==0))
        rhs(J)=v;
    end
    log=struct('rows',J,'widths',widths,'starts',starts,'extr',extr,...
        'maxnorm',wn,'rejected',rejected);
    return
end
error('Burgers:NoFoot','No admissible Burgers interpolation order.')
end
