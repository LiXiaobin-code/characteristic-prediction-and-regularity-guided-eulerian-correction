function C=curve_native(cfg)
S=cfg.spec;
assert(size(cfg.idx,2)==20 && cfg.N==20000)
C.accel=cfg.accel; C.S=S; C.D=2; C.idx=cfg.idx; C.smooth=cfg.defaultScore;
C.db=repmat(S.baseline(41)-S.baseline(40),cfg.N,1);
C.dr=repmat(S.ref(41)-S.ref(40),cfg.N,1);
C.orig=cfg.orig;
C.triple=permute(S.Qdet([1 40 41],:,:),[2 3 1]);
end
