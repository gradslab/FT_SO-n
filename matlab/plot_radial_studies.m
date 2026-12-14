function plot_radial_studies(r,cfg)
f=figure('Color','w','Units','centimeters','Position',[2 2 18 7.5]);
L=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(L); hold(ax,'on');
for i=1:3
    angle=[60 120 165]; angle=angle(i); z=r.radialFT(r.radialFT.angle_deg==angle,:);
    plot(ax,z.gamma,z.pred_ratio,cfg.styles{i},'Color',cfg.colors(i,:),'DisplayName',sprintf('$%g^\\circ$',angle));
    plot(ax,z.gamma,z.ratio_tight,cfg.markers{i},'Color',cfg.colors(i,:),'MarkerFaceColor','w','LineStyle','none','HandleVisibility','off');
end
formatAx(ax,'Chart exponent $\gamma$','Settling / entry-time ratio','(a)'); legend(ax,'Location','northwest','Interpreter','latex');
text(ax,.98,.03,'Lines: exact; markers: first entry','Units','normalized','HorizontalAlignment','right','FontSize',7);
ax=nexttile(L);hold(ax,'on'); cases=[120 0;120 .5;165 0];
for i=1:3
    z=r.radialFxT(r.radialFxT.angle_deg==cases(i,1)&r.radialFxT.omega0==cases(i,2),:);
    plot(ax,z.gamma,z.peak_u,[cfg.styles{i} cfg.markers{i}],'Color',cfg.colors(i,:),'MarkerFaceColor','w','DisplayName',sprintf('$%g^\\circ$, $\\omega_0=%g$',cases(i,:)));
end
set(ax,'YScale','log');formatAx(ax,'Chart exponent $\gamma$','Sampled pre-entry peak $|u_i|$ [rad/s$^2$]','(b)');legend(ax,'Location','northwest','Interpreter','latex');exportFig(f,'fig_radial_performance',cfg);
f=figure('Color','w','Units','centimeters','Position',[2 2 18 7.8]);L=tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
gs=[.5 1 2];
for j=1:3
    ax=nexttile(L);hold(ax,'on');
    for i=1:3
        g=gs(i); lab=sprintf('$\\gamma=%g$',g);
        if j<3
            w=(j-1)*.5; z=r.boundaryInitial(r.boundaryInitial.gamma==g&r.boundaryInitial.omega0==w,:);
            plot(ax,z.delta_rad,z.initial_u,cfg.styles{i},'Color',cfg.colors(i,:),'DisplayName',lab);
            if w==0 || g>(2-cfg.pp)/(cfg.pp-1), K=.8*(4^g)^(cfg.ap-1)/g; else, K=(g+1)*w^2; end
            d=z.delta_rad(z.delta_rad<=.003);plot(ax,d,K*d.^z.pred_slope(1),'.','Color',cfg.colors(i,:),'HandleVisibility','off');
        else
            z=r.boundaryPeak(r.boundaryPeak.gamma==g,:);
            plot(ax,z.delta_rad,z.peak_u,[cfg.styles{i} cfg.markers{i}],'Color',cfg.colors(i,:),'MarkerFaceColor','w','DisplayName',lab);
        end
    end
    if j==3, plot(ax,z.delta_rad,z.lower_bound,'k:','DisplayName','Necessary bound'); end
    set(ax,'XScale','log','YScale','log'); yl='$|u_i(0)|$ [rad/s$^2$]';if j==3, yl='Sampled pre-entry peak $|u_i|$ [rad/s$^2$]'; end
    formatAx(ax,'$\delta=\pi-\theta_0$ [rad]',yl,sprintf('(%c)',char(96+j)));
    if j==1||j==3, legend(ax,'Location','best','Interpreter','latex'); end
end
exportFig(f,'fig_boundary_effort',cfg);
end
function formatAx(ax,xl,yl,lab)
set(ax,'TickLabelInterpreter','latex','FontSize',9.5,'LineWidth',.8,'Box','off','GridAlpha',.18);
set(findobj(ax,'Type','Line'),'LineWidth',1.45);grid(ax,'on');
xlabel(ax,xl,'Interpreter','latex','FontSize',10.5);ylabel(ax,yl,'Interpreter','latex','FontSize',10.5);
title(ax,lab,'FontSize',10,'FontWeight','normal');
end
function exportFig(fig,name,cfg)
if cfg.savePDF
    sz=fig.Position(3:4);set(fig,'PaperUnits','centimeters','PaperSize',sz,'PaperPositionMode','manual','PaperPosition',[0 0 sz]);
    print(fig,fullfile(cfg.outDir,[name '.pdf']),'-dpdf','-painters');
end
end
