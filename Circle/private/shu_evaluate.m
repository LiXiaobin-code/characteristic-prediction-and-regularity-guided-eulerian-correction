function [modes,values] = shu_evaluate(u,owner,blocks,modes,ids,cfg,offset)
% 对给定单元作 P1 投影（offset=0），或在左右四分点/面求值（3/6）。
% 负坐标反射到正坐标的权重表。单元内无量纲坐标 z 属于 [-1/2,1/2]。
N=numel(u);
project=(offset==0);
P=cfg.point; Q=cfg.int0; B=cfg.int1;
values=zeros(numel(ids),2);
if project, tick=6; else, tick=offset; end
for ii=1:numel(ids)
    i=ids(ii);
    if owner(i)>4
        if ~project
            values(ii,1)=modes(i,1)-2*modes(i,2)*(offset/12);
            values(ii,2)=modes(i,1)+2*modes(i,2)*(offset/12);
        end
        continue
    end
    center=u(i);
    width=blocks(i,1);
    q=0; b=0;
    for side=1:2
        if side==1
            s=-1; j=width-1+blocks(i,2);
        else
            s=1; j=-blocks(i,3);
        end
        col=owner(i)+4*(width-1)+80*j+1600*tick;
        v0=0; v1=0;
        for k=0:width-1
            m=i+s*(k-j);
            if m<1, m=m+N; elseif m>N, m=m-N; end
            dv=u(m)-center;
            if project
                v0=v0+Q(k+1,col)*dv;
                v1=v1+B(k+1,col)*dv;
            else
                v0=v0+P(k+1,col)*dv;
            end
        end
        if project
            q=q+(.5*center+v0);
            b=b+s*(.125*center+v1);
        else
            values(ii,side)=center+v0;
        end
    end
    if project
        modes(i,1)=q;
        modes(i,2)=6*b;
    end
end
end
