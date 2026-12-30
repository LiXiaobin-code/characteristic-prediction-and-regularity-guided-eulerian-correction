function C=curve_native(cfg)
% 椭圆上，同一曲率组的矩阵以第一象限的节点顺序存放。
S=cfg.spec;
assert(cfg.N==S.N && cfg.k==20 && cfg.detScale==S.detScale && ...
    cfg.detAlpha==S.alpha && isequal(cfg.X,S.X) && isequal(cfg.orig,S.orig))
C.S=S; C.D=2;
C.idx=S.idx;
C.smooth=cfg.defaultScore;
C.db=S.baseline(S.group,41)-S.baseline(S.group,40);
C.dr=S.ref(S.group,41)-S.ref(S.group,40);
end
