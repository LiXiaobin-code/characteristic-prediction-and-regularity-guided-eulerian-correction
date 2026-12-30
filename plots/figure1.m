function figure1
% Two time levels, viewed obliquely. Coordinates are schematic.
fig=paper_figure(11.8,7.35);
ax=axes(fig,'Position',[0 0 1 1]); hold(ax,'on')
axis(ax,[0 12 0 7.5]); axis(ax,'off')
blue=[.09 .33 .55]; red=[.83 .22 .05]; violet=[.48 .17 .65]; green=[.12 .48 .33];
s=linspace(0,2*pi,301); x=5.75; T=[1.84 5.72];
for j=1:2
    y=T(j);
    for z=-.17:.02:0
        fill(x+[4.15*cos(s) 1.8*cos(fliplr(s))],y+z+[1.51*sin(s) .649*sin(fliplr(s))], ...
            [.36 .49 .55]+.22*(1+z/.17),'EdgeColor','none')
    end
    for r=4.15:-.05:1.84
        f=.5+.5*cos((r-2.97)*pi/1.21);
        fill(x+[r*cos(s) 1.8*cos(fliplr(s))],y+[.364*r*sin(s) .655*sin(fliplr(s))], ...
            [.77 .84 .87]+f*[.13 .09 .07],'EdgeColor','none')
    end
    for r=2:.41:4.1
        k=round(12*r); a=(1:k)*(2*pi/k)+r;
        plot(x+r*cos(a),y+.364*r*sin(a),'.','Color',[.35 .49 .55],'MarkerSize',6)
    end
    band(x,y,2.19,blue,[.76 .86 .95],'-')
    band(x,y,1.96,green,[.78 .91 .80],'--')
    u=7.13+.49*cos(s); v=y-1.114+.155*sin(s)+.043*cos(s);
    if j==2
        fill(u,v,[1 .80 .52],'EdgeColor',red,'LineWidth',1.7)
        plot(7.13+(-2:2)*.17,y-1.114+(-2:2)*.017,'.','Color',red,'MarkerSize',13)
    else
        plot(u,v,'--','Color',red,'LineWidth',1.4)
        fill(u-2.65,v-.03-.085*cos(s),[.88 .82 .96],'EdgeColor',violet,'LineWidth',1.6)
        plot(4.48+(-2:2)*.17,y-1.144-(-2:2)*.017,'.','Color',violet,'MarkerSize',13)
    end
end
txt(5.75,5.76,{'$t_{n+1}$','Predicted solution','$u_*^{n+1}$'},[.07 .16 .24])
txt(5.75,1.89,{'$t_n$','Accepted solution','$u_h^n$'},[.07 .16 .24])
xx=[7.11 6.82 5.8 5.02 4.54 4.48]; yy=[4.62 4 3.68 3 1.7 .72];
q=linspace(1,6,151); plot(pchip(1:6,xx,q),pchip(1:6,yy,q),'Color',violet,'LineWidth',2.25)
arrow(4.5,1.07,4.48,.72,violet,'-')
arrow(7.28,.73,7.28,4.62,red,'--')
txt(2.54,3.54,'Characteristic backtracking',violet)
txt(9.49,3.26,'Local Eulerian correction',red)
arrow(3.65,4.75,2.7,6.97,blue,'-')
txt(1.48,6.98,{'Diffusive buffer','$c_{\rm diff}\sqrt{\varepsilon\Delta t}$'},blue)
arrow(5.15,4.54,3.08,4.12,green,'-')
txt(1.56,4.18,{'Advective buffer','$a_{\max}\Delta t$'},green)
arrow(7.53,4.67,9.17,4.39,red,'-')
txt(10.48,4.37,{'Detected region','$\mathcal D_D\cup\mathcal D_F$'},red)
arrow(4.03,.71,2.57,.85,violet,'-')
txt(1.44,.79,{'Departure','neighbourhood'},violet)
arrow(7.76,.85,8.96,.46,blue,'-')
txt(10.37,.48,{'Artificial boundary','$\Gamma_c$'},blue)
write_pdf(fig,'fig01_local_domain')

    function band(cx,cy,radius,edge,face,style)
        ang=linspace(-1,1,90);
        X=cx+radius*ang;
        Y=cy-1.14+.20*ang.^2;
        h=.32*(radius-1.23)*sqrt(1-ang.^6);
        fill([X fliplr(X)],[Y+h fliplr(Y-h)],face,'EdgeColor',edge,'LineStyle',style,'LineWidth',1.4)
    end
    function txt(x0,y0,str,col)
        text(ax,x0,y0,str,'HorizontalAlignment','center','Color',col,'FontSize',14)
    end
    function arrow(x1,y1,x2,y2,col,style)
        annotation(fig,'arrow',[x1 x2]/12,[y1 y2]/7.5,'Color',col, ...
            'LineStyle',style,'LineWidth',1.5,'HeadLength',8,'HeadWidth',7);
    end
end
