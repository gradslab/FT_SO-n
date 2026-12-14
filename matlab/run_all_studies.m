function results = run_all_studies(savePDF, saveData)
% RUN_ALL_STUDIES Recompute all seven manuscript figures from initial states.
% No CSV/MAT inputs. No physical trajectory is reconstructed from an auxiliary
% solution. Only Fig. 1 is an ambient-coordinate mathematical experiment.
% MATLAB R2020a+. First-entry metrics replace the older dwell-based metrics;
% no trajectory is artificially extended after an integration event.
if nargin<1, savePDF=false; end
if nargin<2, saveData=false; end
validateattributes(savePDF,{'logical'},{'scalar'});
validateattributes(saveData,{'logical'},{'scalar'});
cfg = settings(savePDF,saveData);
if (savePDF||saveData)&&~isfolder(cfg.outDir), mkdir(cfg.outDir); end
fprintf('\n1/6: Ambient chart-domain experiment\n');
[results.boundary,results.boundaryTraces,results.logInvariant]=boundaryStudy(cfg);
fprintf('\n2/6: Physical fixed-axis initial-condition sweeps\n');
results.sweep=sweepStudy(cfg);
fprintf('\n3/6: Physical SO(3) and SO(4) closed loops\n');
[results.physical,results.traces]=physicalStudy(cfg);
make_manuscript_figures(results,savePDF,cfg.outDir);
fprintf('\n4/6: Physical radial-chart FT and FxT sweeps\n');
results.radialFT=radialFT(cfg);
results.radialFxT=radialFxT(cfg);
fprintf('\n5/6: Boundary feedback and direct trajectory peaks\n');
[results.boundaryInitial,results.boundaryPeak,results.boundarySensitivity]=boundaryStudyPhysical(cfg);
plot_radial_studies(results,cfg);
fprintf('\n6/6: Direct physical published-controller benchmarks\n');
results.benchmarks=run_lie_studies(savePDF,saveData,cfg.outDir);
if saveData
    keys={'boundary','logInvariant','sweep','physical','radialFT','radialFxT', ...
        'boundaryInitial','boundaryPeak','boundarySensitivity'};
    for k=1:numel(keys)
        writetable(results.(keys{k}),fullfile(cfg.outDir,[keys{k} '.csv']));
    end
    for k=1:numel(results.traces)
        writetable(results.traces{k}.full,fullfile(cfg.outDir,sprintf('physical_%02d.csv',k)));
    end
end
fprintf('\nAll study functions returned. Inspect status fields and NaN values before using results.\n');
disp(results.physical); disp(results.boundarySensitivity);
end

function cfg=settings(savePDF,saveData)
cfg.savePDF=savePDF; cfg.saveData=saveData;
cfg.outDir=fullfile(fileparts(mfilename('fullpath')),'figures');
cfg.p=.65; cfg.pp=1.35; cfg.a=cfg.p/(2-cfg.p); cfg.ap=cfg.pp/(2-cfg.pp);
cfg.gamma=[.25 .5 .75 1 1.5 2 3];
cfg.J=diag([.8 1.1 1.4]); cfg.G=diag([1 1.4 1.8]);
cfg.eps=1e-4; cfg.epsTight=1e-6;
cfg.ode=odeset('RelTol',1e-9,'AbsTol',1e-11,'MaxStep',.02);
cfg.lie=struct('rtol',1e-7,'atol',1e-9,'maxStep',.01,'maxTime',12, ...
    'entry',1e-5,'maxTrials',1e6,'minStep',1e-13);
cfg.colors=[0 .447 .698;.835 .369 0;0 .62 .45;.8 .475 .655];
cfg.styles={'-','--','-.',':'}; cfg.markers={'o','s','^','d'};
end

%% 1. Ambient auxiliary dynamics: intentional, NOT a physical simulation.
function [summary,traces,invariant]=boundaryStudy(cfg)
modes={'linear','FT','FxT'}; rows=cell(3,4); traces=cell(3,1);
for k=1:3
    mode=modes{k}; rhs=@(~,z)[z(2);auxiliary_law(z(1),z(2),mode)];
    % Continue in the ambient Euclidean space to demonstrate boundary escape.
    ev=odeset(cfg.ode,'Events',@logCrossing);
    [t,z,te,~,ie]=ode15s(rhs,(0:.01:8)',[0;20],ev);
    crossings=te(ie==1);
    assert((t(end)>=8-1e-9||any(ie==2))&&~isempty(crossings),'Incomplete ambient experiment.');
    traces{k}=table(t,z(:,1),z(:,2),'VariableNames',{'t','xi','eta'});
    rows(k,:)={mode,crossings(1),max(abs(z(:,1))),min(2./hypot(1,z(:,1)/2))};
end
summary=cell2table(rows,'VariableNames',{'mode','boundary_time','max_abs_x','min_cayley_sigma'});
% Small initial condition: integrate actual fixed-axis LOG feedback, not
% an auxiliary solution. In this invariant one-axis case xi=theta exactly.
z=simulate_fixed_axis(.5,.2,1,'FxT',8,cfg.eps,cfg.ode,'log');
q1=cfg.a+1; q2=cfg.ap+1;
W=.5*z.omega.^2+2/q1*abs(z.theta).^q1+.8/q2*abs(z.theta).^q2;
cLower=2*pi^q1/q1+.8*3^(1-q2/2)*pi^q2/q2;
invariant=table(W(1),cLower,max(abs(z.theta)),z.Properties.UserData.firstEntry, ...
    'VariableNames',{'initial_energy','boundary_energy_lower_bound','max_abs_x','first_entry_s'});
end
function [v,term,dir]=logCrossing(~,z)
v=[pi-abs(z(1));max(abs(z))-1e-5];term=[0;1];dir=[-1;-1];
end

%% 2. Physical fixed-axis sweeps, Cayley chart, no inverse chart.
function T=sweepStudy(cfg)
values={logspace(-1,2,13),[10 30 60 90 120 150 165 175 178 179]};
keys={'rate','angle'};modes={'linear','FT','FxT'}; rows={};
for j=1:2
    for k=1:3
        for val=values{j}
            th=0;w=0;if j==1,w=val;else,th=deg2rad(val);end
            z=simulate_fixed_axis(th,w,1,modes{k},20,cfg.eps,cfg.ode,'radial');
            info=z.Properties.UserData;
            rows(end+1,:)={keys{j},val,modes{k},info.firstEntry,min(2*cos(z.theta/2)),info.status}; %#ok<AGROW>
        end
    end
end
T=cell2table(rows,'VariableNames',{'sweep','value','mode','settle_physical_s','min_sigma_IplusR','status'});
end

%% 3. Direct full-dimensional plant. No postprocessing from auxiliary state.
function [summary,traces]=physicalStudy(cfg)
cases={3,0,'linear';3,0,'FT';3,0,'FxT';3,.04,'FxT';3,0,'PD';4,0,'FxT';4,.04,'FxT'};
rows=cell(7,10);traces=cell(7,1);
for k=1:size(cases,1)
    n=cases{k,1};beta=cases{k,2};mode=cases{k,3};B=skew_basis(n);m=size(B,3);
    v=(1:m)'; scale=2.35;if n==3,scale=2.05;end
    Re0=expm(hat_basis(scale*v/norm(v),B));we0=linspace(.6,-.4,m)';
    if n==3
        [Rd,wd,~]=reference3(0);R0=Rd*Re0;O0=we0+Re0'*wd;
    else
        R0=Re0;O0=we0;
    end
    opt=cfg.lie;
    if strcmp(mode,'linear')||strcmp(mode,'PD'),opt.entry=0;end % full horizon
    model=@(t,R,O) physicalModel(t,R,O,B,mode,beta,cfg);
    [tr,info]=simulate_lie_plant(R0,O0,B,model,opt);
    % Earlier 1e-4 threshold estimated from actual integrated samples only.
    j=find(max(tr.attitude_error,tr.rate_error)<=cfg.eps,1);Te=NaN;
    if ~isempty(j),Te=tr.t(j);end
    traces{k}=struct('full',tr,'info',info);
    rows(k,:)={n,beta,mode,Te,max(tr.input_norm),trapz(tr.t,tr.input_norm.^2), ...
        min(tr.chart_margin),tr.t(end),max(tr.orthogonality_error),info.status};
    fprintf('  SO(%d), %s, beta=%g: %s, t_end=%g\n',n,mode,beta,info.status,tr.t(end));
end
summary=cell2table(rows,'VariableNames',{'n','beta','mode','first_entry_s','peak_input','int_input2', ...
    'min_sigma_IplusR','end_s','max_orthogonality','status'});
end
function [dO,Re,we,input]=physicalModel(t,R,O,B,mode,beta,cfg)
n=size(R,1);
if n==3
    [Rd,wd,ud]=reference3(t);Re=Rd'*R;ad=Re'*wd;we=O-ad;
else
    Re=R;we=O;
end
if strcmp(mode,'PD')
    u=-2*vee_basis((cfg.G*Re-Re'*cfg.G)/2,B)-2.5*we;
else
    u=polynomial_chart_feedback(Re,we,B,beta,mode);
end
if n==3
    % Torque is computed then applied to Euler's equation, at every stage.
    input=cross(O,cfg.J*O)+cfg.J*(u+Re'*ud-cross(we,ad));
    dO=cfg.J\(input-cross(O,cfg.J*O));
else
    % Reduced SO(4) model, not a three-dimensional rigid-body torque.
    input=u;dO=input;
end
end
function [Rd,wd,ud]=reference3(t)
a=[1;-2;1]/sqrt(6);B=skew_basis(3);
Rd=expm(hat_basis(.55*sin(.8*t)*a,B));wd=.44*cos(.8*t)*a;ud=-.352*sin(.8*t)*a;
end

%% 4. Radial chart studies. The theoretical ratio is computed only for plotting.
function T=radialFT(cfg)
rows=zeros(3*numel(cfg.gamma),10); status=cell(size(rows,1),1);j=0;
for angle=[60 120 165]
    th=deg2rad(angle);x0=2*tan(th/2);first=j+1;
    for g=cfg.gamma
        z=simulate_fixed_axis(th,0,g,'FT',60,cfg.epsTight,cfg.ode,'radial');
        info=z.Properties.UserData;j=j+1;
        rows(j,1:7)=[angle,g,info.entryLoose,info.firstEntry, ...
            (1+x0^2)^((g-1)*(1-cfg.p)/(2*(2-cfg.p))),max(abs(z.u)),trapz(z.t,z.u.^2)];
        status{j}=info.status;
        if ~strcmp(info.status,'entry'),rows(j,6:7)=NaN;end
    end
    ids=first:j;base=ids(rows(ids,2)==1);
    rows(ids,8)=rows(ids,3)/rows(base,3);rows(ids,9)=rows(ids,4)/rows(base,4);
    rows(ids,10)=4*th./(rows(ids,5)*rows(base,4)).^2; % illustrative proxy only
end
T=array2table(rows,'VariableNames',{'angle_deg','gamma','T_eps','T_tight','pred_ratio', ...
    'peak_u','integral_u2','ratio_eps','ratio_tight','lower_proxy'});
T.status=status;
end
function T=radialFxT(cfg)
rows=[];status={};cases=[120 0;165 0;120 .5];
for i=1:size(cases,1)
    for g=cfg.gamma
        z=simulate_fixed_axis(deg2rad(cases(i,1)),cases(i,2),g,'FxT',20,cfg.eps,cfg.ode,'radial');
        info=z.Properties.UserData;
        rows(end+1,:)=[cases(i,:),g,info.firstEntry,max(abs(z.u)),trapz(z.t,z.u.^2)]; %#ok<AGROW>
        status{end+1,1}=info.status; %#ok<AGROW>
        if ~strcmp(info.status,'entry'),rows(end,5:6)=NaN;end
    end
end
T=array2table(rows,'VariableNames',{'angle_deg','omega0','gamma','T_eps','peak_u','integral_u2'});T.status=status;
end

%% 5. Evaluate physical feedback at initial states; integrate for peak study.
function [T,P,S]=boundaryStudyPhysical(cfg)
rows=[];
for g=cfg.gamma
    for w=[0 .5]
        if w==0,exponent=1-g*(cfg.ap-1);else,exponent=-max([g*(cfg.ap-1)-1,(g+1)*(cfg.pp-1),1]);end
        for delta=logspace(-6,log10(.3),61)
            u=fixed_axis_feedback(pi-delta,w,g,'FxT','radial');
            rows(end+1,:)=[g,w,delta,abs(u),exponent]; %#ok<AGROW>
        end
    end
end
T=array2table(rows,'VariableNames',{'gamma','omega0','delta_rad','initial_u','pred_slope'});
rows=[];status={};sr=[];
for g=[.5 1 2]
    for angle=[150 165 175 178 179]
        th=deg2rad(angle);
        z=simulate_fixed_axis(th,.5,g,'FxT',20,cfg.eps,cfg.ode,'radial');
        info=z.Properties.UserData; peak=max(abs(z.u));
        if ~strcmp(info.status,'entry'),peak=NaN;end
        rows(end+1,:)=[g,angle,pi-th,peak,.5^2/(2*(pi-th)),rad2deg(max(z.theta)),info.firstEntry]; %#ok<AGROW>
        status{end+1,1}=info.status; %#ok<AGROW>
        if angle==179
            tight=odeset(cfg.ode,'RelTol',1e-10,'AbsTol',1e-12,'MaxStep',.01);
            zz=simulate_fixed_axis(th,.5,g,'FxT',20,cfg.eps,tight,'radial');
            ip=zz.Properties.UserData;pt=NaN;if strcmp(ip.status,'entry'),pt=max(abs(zz.u));end
            sr(end+1,:)=[g,peak,pt,abs(pt-peak)/abs(pt),info.firstEntry,ip.firstEntry]; %#ok<AGROW>
        end
    end
end
P=array2table(rows,'VariableNames',{'gamma','angle_deg','delta_rad','peak_u','lower_bound','max_angle_deg','T_eps'});P.status=status;
S=array2table(sr,'VariableNames',{'gamma','peak_base','peak_tight','relative_change','entry_base','entry_tight'});
end
