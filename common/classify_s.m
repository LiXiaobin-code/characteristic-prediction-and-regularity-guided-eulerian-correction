function [rbf,dg,fv,limits]=classify_s(s)
% 式 (2.15) 使用内蕴 Sobolev 阶 s。第四个输出供主脚本保存分区阈值。
sD=1.5;
sR=2.5;
rbf=s>sR;
if nargout>1
    dg=s>sD & s<=sR;
    fv=s<=sD;
end
if nargout>3, limits=[sD sR]; end
end
