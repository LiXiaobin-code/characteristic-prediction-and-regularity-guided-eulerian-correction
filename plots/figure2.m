function figure2(folder)
% Unit circle. Samples after one and ten complete revolutions.
if nargin == 0
    folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Circle','computed');
end
methods = {'rbffd','fv','cpec'};
labels = {'RBF-FD','$P_0$-FV','CPEC'};
colors = [24 86 160;212 84 18;0 131 102]/255;
styles = {'-','--','-.'};
k = 2:.5:14;
cycles = [1 10];
fig = paper_figure(12.2,10.8);
colormap(fig,turbo(256))
for j = 1:2
    x0 = .105+.402*(j-1);
    top = axes(fig,'Position',[x0 .797 .375 .158]);
    hold(top,'on')
    for m = 1:3
        D = load(fullfile(folder,sprintf('%s_%d.mat',methods{m},cycles(j))));
        assert(isequal(D.k(:)',k) && D.turn==cycles(j))
        n = size(D.samples,1);
        theta = ((1:n)'-.5)*(2*pi/n);
        plot(top,theta,D.samples(:,k==10),styles{m},'Color',colors(m,:),'LineWidth',1.25)
        ax = axes(fig,'Position',[x0 .551-(m-1)*.228 .375 .207]);
        % Interpolate log error in k for colour only. Keep the measured rows.
        z = log10(max(eps,abs(D.samples-shu_profile(theta))));
        fine = (k(1)-.25):1/64:(k(end)+.25);
        img = zeros(numel(fine),n,'uint8');
        for a = 1:512:n
            I = a:min(a+511,n);
            v = pchip(k,z(I,:),min(k(end),max(k(1),fine)));
            img(:,I) = uint8(floor(256*(v'+6)/6));
        end
        image(ax,'XData',theta([1 end]),'YData',fine([1 end]),'CData',img)
        set(ax,'YDir','reverse','YTick',2:2:14,'TickLabelInterpreter','latex', ...
            'YTickLabel',compose('$10^{-%d}$',2:2:14),'Layer','top','Box','on')
        xlim(ax,[0 2*pi]); ylim(ax,fine([1 end])); xticks(ax,0:pi/2:2*pi)
        if j==1
            ylabel(ax,'$\varepsilon$','Interpreter','latex')
            text(ax,-.234,.50,['(' char(97+m) ') ' labels{m}],'Units','normalized', ...
                'HorizontalAlignment','center','Rotation',90,'FontSize',14)
        else
            yticklabels(ax,{})
        end
        if m==3
            xticklabels(ax,{'$0$','$\pi/2$','$\pi$','$3\pi/2$','$2\pi$'})
            xlabel(ax,'$\theta$','Interpreter','latex')
            names = {'1 cycle','10 cycles'};
            text(ax,.5,-.343,names{j},'Units','normalized','FontSize',14,'HorizontalAlignment','center')
        else
            xticklabels(ax,{})
        end
    end
    xlim(top,[0 2*pi]); ylim(top,[-.6 1.65])
    set(top,'XColor','none','YColor','none','YGrid','on','GridLineStyle',':', ...
        'GridColor',[.62 .70 .8],'GridAlpha',.90,'YTick',-.5:.5:1.5,'TickLength',[0 0])

    if j==1
        for u=-.5:.5:1.5
            text(top,-.115,u,sprintf('$%g$',u),'HorizontalAlignment','right','FontSize',12)
        end
        text(top,-.09,.5,'$u_h$','Units','normalized','Rotation',90, ...
            'HorizontalAlignment','center','FontSize',14)
        text(top,-.234,.50,'(a) $\varepsilon=10^{-10}$','Units','normalized', ...
            'HorizontalAlignment','center','Rotation',90,'FontSize',14)
        heading='$T=2\pi$';
    else
        heading='$T=20\pi$';
    end
    title(top,heading,'Interpreter','latex','FontSize',16)
end
% Place the shared key above both panels, clear of the two pulse profiles.
key = axes(fig,'Position',[.439 .908 .111 .092]);
axis(key,[0 1 0 1]); axis(key,'off'); hold(key,'on')
fill(key,[0 1 1 0],[0 0 1 1],'w','EdgeColor','none')
for m=1:3
    y=1-(m-.5)/3;
    plot(key,[.08 .355],[y y],styles{m},'Color',colors(m,:),'LineWidth',1.25)
    text(key,.417,y,labels{m},'FontSize',12,'VerticalAlignment','middle')
end
barax = axes(fig,'Position',[.912 .095 .013 .663]);
imagesc(barax,[0 1],[-6 0],(-6:.01:0)')
set(barax,'YDir','normal','YAxisLocation','right','YTick',-6:0,'XTick',[], ...
    'TickLabelInterpreter','latex','YTickLabel',compose('$10^{%d}$',-6:0))
ylabel(barax,'$|u_h^\varepsilon(\theta,T)-u^0(\theta,T)|$','Interpreter','latex')
write_pdf(fig,'fig02_shu')
end
