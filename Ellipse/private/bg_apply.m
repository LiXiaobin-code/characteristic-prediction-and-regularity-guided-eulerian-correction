function W=bg_apply(R,K,p)
W=pagemtimes(R.row,[K;p]);
err=p-pagemtimes(pagetranspose(R.P),W);
W=W+pagemtimes(pagetranspose(R.G),err);
end
