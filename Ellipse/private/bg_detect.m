function [raw,flags,nIQR]=bg_detect(u,cfg)
% 同一检测值用于分区和核阶选择，未过筛模板取 5.1。
[raw,flags,nIQR]=native_regularity(u,curve_native(cfg));
end
