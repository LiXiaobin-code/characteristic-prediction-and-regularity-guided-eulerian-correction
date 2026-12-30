function blocks = shu_blocks(owner,starts,shift)
% 单元内积分与最终采样的同侧支撑。每行给出宽度及左右半格的首偏移。
n=numel(owner);
blocks=zeros(n,3);
rbf=owner<=4;
L=zeros(n,1); R=L;
for j=1:19
    L=L+(L==j-1 & circshift(rbf,j));
    R=R+(R==j-1 & circshift(rbf,-j));
end
width=min(20,1+L+R);
assert(all(width(rbf)>=4),'存在不足四点的孤立 RBF 段。');
blocks(rbf,1)=width(rbf);
for side=0:1
    a=starts;
    a(shift==0)=-10+side;
    a=min(max(a,max(-L,1-width)),min(0,R-width+1));
    blocks(rbf,side+2)=a(rbf);
end
end
