function [q,owner,work] = cyclide_frame(folder,t,k,time)
% Strong vertices are shared. Traces on corrected triangles are independent.
tags={'1em2','1em5','1em10','0'};
epsilon=[1e-2 1e-5 1e-10 0];
D=load(fullfile(folder,sprintf('eps_%s_t%d.mat',tags{k},time)));
assert(D.step==130*time && D.dt==1/130 && D.viscosity==epsilon(k))
assert(numel(D.u)==max(t(:)) && numel(D.owner)==size(t,1))
assert(all(ismember(D.owner,[1 4 5])) && isequal(size(D.traces),[nnz(D.owner~=1) 3]))
work=logical(D.work);
assert(isequal(size(work),size(D.owner)) && all(work(D.owner~=1)))
owner=D.owner;
q=D.u(t);
q(owner~=1,:)=D.traces;
assert(isequal(size(t),size(q)) && all(isfinite(q),'all'))
end
