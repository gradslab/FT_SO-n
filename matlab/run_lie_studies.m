function results = run_lie_studies(savePDF,saveData,out)
% RUN_LIE_STUDIES Direct physical rigid-body tracking, no auxiliary solver.
%   results = run_lie_studies(false,false);  % display only
%   results = run_lie_studies(true,true);    % display + PDF + CSV
% MATLAB R2020a+. All feedback stages use the actual torque law.
if nargin<1, savePDF=false; end
if nargin<2, saveData=false; end
validateattributes(savePDF,{'logical'},{'scalar'});
validateattributes(saveData,{'logical'},{'scalar'});
J=diag([.8 1.1 1.4]); b=[1;2;3]/sqrt(14);
R0=expSO3(2.05*b); [~,wd0,~]=reference(0); O0=R0.'*wd0;
names={'FxT:1','FxT:0.5','Zou','Guan'};
protocols={'unscaled','matched','tight'};
rows={}; traces=cell(4,3);
if nargin<3, out=fullfile(fileparts(mfilename('fullpath')),'figures');end
if (savePDF||saveData)&&~isfolder(out), mkdir(out); end
for i=1:numel(names)
    c=1;
    for j=1:3
        opts=struct('rtol',1e-7,'atol',1e-9,'maxStep',.01,'maxTime',80, ...
            'entry',1e-3,'maxTrials',1e6,'minStep',1e-11);
        if j==3, opts.rtol=1e-8;opts.atol=1e-10;opts.maxStep=.005;end
        [z,info]=integrate(R0,O0,J,names{i},c,opts);
        traces{i,j}=z; T=NaN; if info.success,T=z.t(end);end
        rows(end+1,:)={names{i},protocols{j},c,T,max(z.torque),trapz(z.t,z.torque.^2), ...
            min(z.margin),max(z.orthogonality),max(abs(z.det_error)),info.accepted, ...
            info.rejected,info.minStep,info.success}; %#ok<AGROW>
        fprintf('%s %s: t=%.6g, success=%d, accepted=%d\n',names{i},protocols{j},T,info.success,info.accepted);
        if saveData
            writetable(z,fullfile(out,[strrep(names{i},':','_') '_' protocols{j} '.csv']));
        end
        if j==1
            if ~info.success, warning('Unscaled trial incomplete: %s',names{i}); break;end
            c=T/5;
        end
    end
end
results.summary=cell2table(rows,'VariableNames',{'controller','protocol','scale','T_entry', ...
    'peak_tau','integral_tau2','min_margin','orthogonality','det_error','accepted','rejected','min_step','success'});
results.traces=traces;disp(results.summary);
if saveData,writetable(results.summary,fullfile(out,'direct_benchmarks.csv'));end
plotResults(traces,names,savePDF,out);
end

function [z,info]=integrate(R,O,J,name,c,opt)
% Adaptive RKMK4, local exponential coordinates. Keep the two half steps,
% compare against one full step; no matrix projection or normalization.
t=0; h=opt.maxStep; n=1; count=0; rejected=0; minStep=h;
D=zeros(4096,8); D(n,:)=observe(t,R,O,J,name,c); hit=false;
for it=1:opt.maxTrials
    if t>=opt.maxTime,break;end
    h=min([h,opt.maxStep,opt.maxTime-t]);if h<opt.minStep,break;end
    [Rf,Of]=lieStep(t,R,O,h,J,name,c);
    [Rm,Om]=lieStep(t,R,O,h/2,J,name,c);
    [Rn,On]=lieStep(t+h/2,Rm,Om,h/2,J,name,c);
    err=max(norm(Rf-Rn,'fro')/(15*(opt.atol+opt.rtol)), ...
        norm(Of-On)/(15*(opt.atol+opt.rtol*max([norm(O),norm(On),.01]))));
    if ~isfinite(err),err=1e8;end
    fac=min(2,max(.1,.9*max(err,1e-12)^(-.2)));
    if err>1,h=h*fac;rejected=rejected+1;continue;end
    count=count+1;minStep=min(minStep,h);
    for j=1:2
        if j==1,ta=t;Ra=R;Oa=O;tb=t+h/2;Rb=Rm;Ob=Om;
        else,ta=t+h/2;Ra=Rm;Oa=Om;tb=t+h;Rb=Rn;Ob=On;end
        obs=observe(tb,Rb,Ob,J,name,c);
        if max(obs(2:3))<=opt.entry
            % Refine first detected threshold crossing by additional Lie steps.
            lo=0;hi=h/2;
            for k=1:35
                hm=(lo+hi)/2;[Rx,Ox]=lieStep(ta,Ra,Oa,hm,J,name,c);
                ox=observe(ta+hm,Rx,Ox,J,name,c);
                if max(ox(2:3))<=opt.entry,hi=hm;else,lo=hm;end
            end
            [Rx,Ox]=lieStep(ta,Ra,Oa,hi,J,name,c);
            obs=observe(ta+hi,Rx,Ox,J,name,c);hit=true;
        end
        n=n+1;if n>size(D,1),D(2*size(D,1),8)=0;end
        D(n,:)=obs;if hit,break;end
    end
    if hit,break;end
    t=t+h;R=Rn;O=On;h=h*fac;
end
z=array2table(D(1:n,:),'VariableNames',{'t','eR','ew','torque','acceleration','margin','orthogonality','det_error'});
info=struct('success',hit,'accepted',count,'rejected',rejected,'minStep',minStep);
end

function [Rn,On]=lieStep(t,R,O,h,J,name,c)
% R(t+s)=R(t) exp(hat(a(s))), a(0)=0.
% Integrate a_dot=J_r(a)^(-1) Omega together with Euler's equation.
z=[zeros(3,1);O];
k1=stage(t,R,z,J,name,c);
k2=stage(t+h/2,R,z+h*k1/2,J,name,c);
k3=stage(t+h/2,R,z+h*k2/2,J,name,c);
k4=stage(t+h,R,z+h*k3,J,name,c);
z=z+h*(k1+2*k2+2*k3+k4)/6;
Rn=R*expSO3(z(1:3));On=z(4:6);
end
function dz=stage(t,Rbase,z,J,name,c)
a=z(1:3);O=z(4:6);R=Rbase*expSO3(a);
[Rd,wd,ud]=reference(t);tau=attitude_torque(R,O,Rd,wd,ud,J,name,c);
% Apply actual body torque to rigid-body dynamics, not to auxiliary dynamics.
dz=[rightJacInv(a,O);J\(tau-cross(O,J*O))];
end
function v=rightJacInv(x,w)
a=norm(x);
if a<1e-3,d=1/12+a^2/720+a^4/30240;else,d=(1-.5*a/tan(.5*a))/a^2;end
v=w+.5*cross(x,w)+d*cross(x,cross(x,w));
end
function R=expSO3(x)
a=norm(x);X=[0 -x(3) x(2);x(3) 0 -x(1);-x(2) x(1) 0];
if a<1e-4,s=1-a^2/6+a^4/120;d=.5-a^2/24+a^4/720;
else,s=sin(a)/a;d=2*(sin(a/2)/a)^2;end
R=eye(3)+s*X+d*X*X;
end
function [Rd,wd,ud]=reference(t)
a=[1;-2;1]/sqrt(6);Rd=expSO3(.55*sin(.8*t)*a);
wd=.44*cos(.8*t)*a;ud=-.352*sin(.8*t)*a;
end
function z=observe(t,R,O,J,name,c)
[Rd,wd,ud]=reference(t);[tau,Re,we,ue]=attitude_torque(R,O,Rd,wd,ud,J,name,c);
z=[t,norm(Re-eye(3),'fro'),norm(we),norm(tau),norm(ue), ...
    sqrt(max(0,1+trace(Re))),norm(R.'*R-eye(3),'fro'),det(R)-1];
end
function plotResults(traces,names,savePDF,out)
fig=figure('Color','w','Units','centimeters','Position',[2 2 18 7.5]);
L=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
colors=[0 .447 .698;.835 .369 0;0 .62 .45;.8 .475 .655];
styles={'-','--','-.',':'};labels={'FxT, $\gamma=1$','FxT, $\gamma=0.5$','Zou et al.','Guan et al.'};
for j=1:2
    ax=nexttile(L);hold(ax,'on');
    for i=1:numel(names)
        z=traces{i,2};if isempty(z),continue;end
        if j==1,y=max(z.eR,z.ew)/1e-3;else,y=z.torque;end
        plot(ax,z.t,y,styles{i},'Color',colors(i,:),'LineWidth',1.5,'DisplayName',labels{i});
    end
    set(ax,'YScale','log','TickLabelInterpreter','latex','FontSize',9.5,'Box','off');grid(ax,'on');
    xlabel(ax,'$t$ [s]','Interpreter','latex','FontSize',10.5);
    if j==1,yline(ax,1,'k:','HandleVisibility','off');ylabel(ax,'$e_\varepsilon(t)$','Interpreter','latex');legend(ax,'Interpreter','latex','Location','best');
    else,ylabel(ax,'$\|\tau(t)\|$ [N m]','Interpreter','latex');end
    title(ax,sprintf('(%c)',char(96+j)),'FontWeight','normal');
end
if savePDF
    sz=fig.Position(3:4);set(fig,'PaperUnits','centimeters','PaperSize',sz,'PaperPositionMode','manual','PaperPosition',[0 0 sz]);
    drawnow;
    print(fig,fullfile(out,'fig_benchmarks.pdf'),'-dpdf','-painters');
end
end
