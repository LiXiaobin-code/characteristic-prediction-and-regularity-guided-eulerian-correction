function q=surface_accept(t,back,local,core,work)
assert(all(work(core)))
q=back(t);
q(core,:)=local(core,:);
assert(isequal(q(~core,:),back(t(~core,:))))
end
