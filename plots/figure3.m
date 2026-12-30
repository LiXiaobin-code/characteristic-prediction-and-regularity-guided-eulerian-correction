function figure3(folder)
% Burgers profiles in the laboratory frame and errors away from the front.
if nargin == 0
    folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Ellipse','computed');
end
D = load(fullfile(folder,'burgers.mat'));
fig = paper_figure(13.6,6.1);
col = [0 .406 .70;0 .50 .357;.575 .167 .570;.13 .13 .15];
style = {'-','-.','--',':'};
label = {'RBF-FD','$P_0$-FV','CPEC','Reference'};
a = axes(fig,'Position',[.068 .16 .405 .79]); hold(a,'on')
b = axes(fig,'Position',[.57 .16 .405 .79]); hold(b,'on')

for j = 1:numel(D.times)
    for m = 1:4
        x = D.s/D.L;
        u = D.U(:,j,m);
        if isfield(D,'xb') && j==2 && (m==1 || m==4)
            % Extra display samples from the final RBF and reference profiles.
            if m==1, x=D.xb; u=D.ub; else, x=D.xf; u=D.uf; end
            [x,I]=sort(mod(x+D.times(j)/D.L,1));
            u=u(I);
        end
        color = col(m,:)+(2-j)*.38*(1-col(m,:));
        plot(a,[x;x+1],[u;u],style{m},'Color',color,'LineWidth',.7*j);
    end
end
axis(a,[.5 1.5 0 1.4]); xticks(a,.5:.25:1.5)
xlabel(a,'$s/L$','Interpreter','latex'); ylabel(a,'$u$','Interpreter','latex')
% The two columns use the same colours and widths as the two profiles.
for j=1:2
    xc=1.064+.14*(j-1);
    text(a,xc,.404,sprintf('$t=%g$',D.times(j)),'FontSize',12,'HorizontalAlignment','center')
    for m=1:4
        y=.392-.078*m;
        color=col(m,:)+(2-j)*.38*(1-col(m,:));
        plot(a,xc+[-.04 .04],[y y],style{m},'Color',color,'LineWidth',.7*j)
        if j==2, text(a,xc+.065,y,label{m},'FontSize',12), end
    end
end
for m=1:3
    plot(b,D.t(2:end),D.E(2:end,m),style{m},'Color',col(m,:),'LineWidth',1.35)
end
set(b,'YScale','log'); xlim(b,[0 D.t(end)]); ylim(b,[2e-7 1.4])
set(b,'YMinorGrid','off','YTick',10.^(-6:0))
ts = 1/.3;
xline(b,ts,'--','HandleVisibility','off')
text(b,ts-.12,.019,'Gradient blow-up ($\varepsilon=0$)   $t_s=10/3$','HorizontalAlignment','right','FontSize',13)
xlabel(b,'Time $t$','Interpreter','latex'); ylabel(b,'$E_h(t)$','Interpreter','latex')
legend(b,label(1:3),'Box','off','Interpreter','latex','Location','southeast')
set([a b],'XGrid','on','YGrid','on','Box','on','GridColor',[.83 .88 .93],'GridAlpha',.90,'TickDir','in','FontSize',14)
set(b,'YMinorGrid','off')
write_pdf(fig,'fig03_burgers')
end
