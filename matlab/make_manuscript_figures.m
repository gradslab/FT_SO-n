function make_manuscript_figures(results,savePDF,outDir)
% MAKE_MANUSCRIPT_FIGURES  Four vector figures for the Automatica manuscript.
%   results = run_all_studies(false,false);
%   make_manuscript_figures(results,true);
% Input is fresh direct simulation output from run_all_studies.
% This helper only composes the current in-memory data; no ODE is solved.
if nargin < 2, savePDF = false; end
if nargin < 3, outDir = fullfile(fileparts(mfilename('fullpath')),'figures'); end
validateattributes(savePDF,{'logical'},{'scalar'});
if savePDF && ~isfolder(outDir), mkdir(outDir); end
modes = {'linear','FT','FxT'};

%% Fig. 1: chart-domain obstruction
[f,L,ax] = makeLayout(1,1,8.6,6.1);
for k=1:numel(modes)
    mode=modes{k}; j=find(strcmp(results.boundary.mode,mode),1);
    tr=results.boundaryTraces{j};
    drawCurve(ax(1),tr.t,tr.xi,mode,0,false);
    s=style(mode,0);
    plot(ax(1),results.boundary.boundary_time(j),pi,'o', ...
        'Color',s.color,'MarkerFaceColor','w','MarkerSize',4, ...
        'HandleVisibility','off');
end
plot(ax(1),[0 8],[pi pi],':','Color',[.2 .2 .2],'DisplayName','$|\xi_1|=\pi$');
plot(ax(1),[0 8],[-pi -pi],':','Color',[.2 .2 .2],'HandleVisibility','off');
xlabel(ax(1),'$t$ [s]'); ylabel(ax(1),'$\xi_1(t)$ (ambient)'); xlim(ax(1),[0 8]);
finish(f,L,ax(1),2,8.6,6.1,'fig_boundary');

%% Fig. 2: two initial-condition sweeps
[f,L,ax]=makeLayout(1,2,17.6,5.7);
keys={'rate','angle'};
for j=1:2
    for k=1:numel(modes)
        mode=modes{k}; tr=results.sweep(strcmp(results.sweep.sweep,keys{j}) & strcmp(results.sweep.mode,mode),:);
        tr=sortrows(tr,'value'); drawCurve(ax(j),tr.value,tr.settle_physical_s,mode,0,true);
    end
    if j==1
        set(ax(j),'XScale','log','XTick',[.1 1 10 100]); xlim(ax(j),[.1 100]);
        xlabel(ax(j),'$\|\Omega_e(0)\|$ [rad/s]');
    else
        xlim(ax(j),[0 180]); xticks(ax(j),0:30:180); xlabel(ax(j),'$\theta_e(0)$ [deg]');
    end
     ylabel(ax(j),'$T_{\mathrm{entry}}$ [s]'); panel(ax(j),j);
end
finish(f,L,ax(1),3,17.6,5.7,'fig_settling');

%% Fig. 3: SO(3) physical tracking
[f,L,ax]=makeLayout(1,3,17.6,6.0);
cols={'attitude_error','rate_error','input_norm'};
labs={'$\|I-R_e(t)\|_F$','$\|\Omega_e(t)\|$ [rad/s]','$\|\tau(t)\|$ [N m]'};
for j=1:3
    for k=reshape(find(results.physical.n==3),1,[])
        tr=results.traces{k}.full; mode=char(string(results.physical.mode(k))); beta=results.physical.beta(k);
        y=tr.(cols{j}); if j<3, y(y<=0)=NaN; end
        drawCurve(ax(j),tr.t,y,mode,beta,false);
    end
    if j<3
        set(ax(j),'YScale','log'); ylim(ax(j),[1e-7 10]);
        plot(ax(j),[0 12],[1e-4 1e-4],':','Color',[.3 .3 .3],'HandleVisibility','off');
    end
    xlim(ax(j),[0 12]); xticks(ax(j),[0 4 8 12]); xlabel(ax(j),'$t$ [s]'); ylabel(ax(j),labs{j}); panel(ax(j),j);
end
finish(f,L,ax(1),3,17.6,6.0,'fig_so3');

%% Fig. 4: SO(4) dimensionless combined error
[f,L,ax]=makeLayout(1,1,8.6,5.8);
for k=reshape(find(results.physical.n==4),1,[])
    tr=results.traces{k}.full; beta=results.physical.beta(k);
    e=max(tr.attitude_error/1e-4,tr.rate_error/1e-4); e(e<=0)=NaN;
    drawCurve(ax(1),tr.t,e,'FxT',beta,false);
end
plot(ax(1),[0 12],[1 1],':','Color',[.3 .3 .3],'DisplayName','$e_\varepsilon=1$');
set(ax(1),'YScale','log'); ylim(ax(1),[1e-3 1e5]); xlim(ax(1),[0 12]); xticks(ax(1),[0 3 6 9 12]);
xlabel(ax(1),'$t$ [s]'); ylabel(ax(1),'$e_\varepsilon(t)$');
finish(f,L,ax(1),2,8.6,5.8,'fig_so4');

%% Local plotting utilities
    function [fig,layout,aa]=makeLayout(nr,nc,w,h)
        fig=figure('Color','w','Units','centimeters','Position',[3 3 w h], ...
            'Renderer','painters','InvertHardcopy','off');
        layout=tiledlayout(fig,nr,nc,'Padding','compact','TileSpacing','compact');
        aa=gobjects(1,nr*nc);
        for ii=1:numel(aa)
            aa(ii)=nexttile(layout); hold(aa(ii),'on'); grid(aa(ii),'on'); box(aa(ii),'on');
            set(aa(ii),'FontSize',9,'TickLabelInterpreter','latex','LineWidth',.7, ...
                'TickDir','out','GridColor',[.88 .88 .88],'GridAlpha',1);
        end
    end
    function finish(fig,layout,first,ncol,w,h,name)
        allAxes=findall(fig,'Type','axes');
        for jj=1:numel(allAxes)
            set(allAxes(jj).XLabel,'Interpreter','latex','FontSize',10);
            set(allAxes(jj).YLabel,'Interpreter','latex','FontSize',10);
        end
        lg=legend(first,'show','Interpreter','latex','Orientation','horizontal', ...
            'NumColumns',ncol,'FontSize',8.5,'Box','off');
        lg.Layout.Tile='north'; lg.AutoUpdate='off';
        drawnow;
        if savePDF
            set(fig,'PaperUnits','centimeters','PaperSize',[w h], ...
                'PaperPositionMode','manual','PaperPosition',[0 0 w h]);
            print(fig,fullfile(outDir,[name '.pdf']),'-dpdf','-painters');
        end
    end
end

function drawCurve(ax,x,y,mode,beta,markers)
s=style(mode,beta); mk='none'; if markers, mk=s.marker; end
plot(ax,x,y,'Color',s.color,'LineStyle',s.line,'LineWidth',1.5, ...
    'Marker',mk,'MarkerSize',4,'MarkerFaceColor','w','DisplayName',s.label);
end
function panel(ax,i)
text(ax,.02,.97,sprintf('(%c)',char(96+i)),'Units','normalized', ...
    'VerticalAlignment','top','FontSize',9,'BackgroundColor','w');
end
function s=style(mode,beta)
switch mode
    case 'linear', s=struct('color',[0 114 178]/255,'line','--','marker','s','label','Linear');
    case 'FT', s=struct('color',[213 94 0]/255,'line','-.','marker','^','label','FT');
    case 'FxT'
        if beta==0
            s=struct('color',[0 128 91]/255,'line','-','marker','o','label','FxT');
        else
            s=struct('color',[148 70 133]/255,'line','--','marker','d','label',sprintf('FxT ($\\beta=%g$)',beta));
        end
    case 'PD', s=struct('color',[.25 .25 .25],'line',':','marker','v','label','Geometric PD');
    otherwise, error('Unknown mode: %s',mode);
end
end
