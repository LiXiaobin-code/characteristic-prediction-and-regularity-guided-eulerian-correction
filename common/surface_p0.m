function q=surface_p0(q,owner)
fv=owner==5;
q(fv,:)=repmat(mean(q(fv,:),2),1,3);
assert(all(q(fv,:)==q(fv,1),'all'))
end
