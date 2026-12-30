function [raw,flags,nIQR]=shu_detect(u,cfg)
C=curve_native(cfg);
[raw,flags,nIQR]=native_regularity(u,C);
end
