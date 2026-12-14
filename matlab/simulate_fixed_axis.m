function z=simulate_fixed_axis(theta0,omega0,g,mode,T,threshold,options,chartName)
% DIRECT physical one-axis integration. The subgroup is Abelian: the Lie
% exponential angle obeys theta_dot=omega exactly, since dexp is identity.
% Use a stiff solver on the physical angle and rate, not on H and H'*omega.
% R=exp(theta*hat(e1)); no inverse chart, angle wrapping or state reset.
% Stop at simultaneous error threshold; also detect an earlier loose crossing.
J1=.8; % same principal inertia as the nominal full rigid body
assert(abs(theta0)<pi && threshold>0 && g>0);
opts=odeset(options,'Events',@events);
if physicalError([theta0;omega0])<=threshold
    z=makeTrace(0,[theta0;omega0]);
    z.Properties.UserData=struct('firstEntry',0,'entryLoose',0,'status','entry');return
end
try
    sol=ode15s(@rhs,[0 T],[theta0;omega0],opts);
catch ME
    warning('Fixed-axis integration failed (g=%g, theta=%g): %s',g,theta0,ME.message);
    z=makeTrace(0,[theta0;omega0]);
    z.Properties.UserData=struct('firstEntry',NaN,'entryLoose',NaN,'status','solver_failure');return
end
% Sampling at actual solver nodes and physical-angle crossings catches narrow
% input peaks during rapid passages. No auxiliary state is solved or loaded.
tEnd=sol.x(end); t=unique([sol.x,linspace(0,tEnd,max(2,ceil(tEnd/.01)+1))]);
levels=unique([linspace(-2,2,401),pi-logspace(-7,-.1,80),-pi+logspace(-7,-.1,80)]);
extra=[];
for k=1:numel(sol.x)-1
    a=sol.y(1,k);b=sol.y(1,k+1);
    if max(abs(sol.y(2,k:k+1)))<1e-2 || a==b,continue;end
    ls=levels(levels>min(a,b)&levels<max(a,b));
    for ell=ls
        try
            extra(end+1)=fzero(@(tt)deval(sol,tt,1)-ell,[sol.x(k),sol.x(k+1)]); %#ok<AGROW>
        catch
            % The dense solution can fail to bracket due to roundoff. The
            % solver nodes remain in the record; report the sampled peak only.
        end
    end
end
t=unique([t,extra]);v=deval(sol,t);z=makeTrace(t,v);
info=struct('firstEntry',NaN,'entryLoose',NaN,'status','horizon');
if physicalError([theta0;omega0])<=1e-4,info.entryLoose=0;end
if isfield(sol,'ie')
    j=find(sol.ie==3,1);if ~isempty(j),info.entryLoose=sol.xe(j);end
    if any(sol.ie==2),info.status='domain_exit';
    elseif any(sol.ie==1),info.status='entry';info.firstEntry=sol.xe(find(sol.ie==1,1));end
end
if strcmp(info.status,'horizon')&&tEnd<T-1e-9,info.status='solver_failure';end
if threshold==1e-4 && strcmp(info.status,'entry'),info.entryLoose=info.firstEntry;end
if any(abs(z.theta)>=pi)||any(~isfinite(z.u)),info.status='invalid_domain';info.firstEntry=NaN;info.entryLoose=NaN;end
if ~strcmp(info.status,'entry'),warning('Fixed-axis trial: %s (g=%g, theta0=%g, rate0=%g).',info.status,g,theta0,omega0);end
z.Properties.UserData=info;
    function dz=rhs(~,v)
        u=fixed_axis_feedback(v(1),v(2),g,mode,chartName);
        tau=J1*u; % physically applied principal-axis torque
        dz=[v(2);tau/J1];
    end
    function [value,terminal,direction]=events(~,v)
        e=physicalError(v);value=[e-threshold;pi-abs(v(1));e-1e-4];
        if threshold>=1e-4,value(3)=1;end % avoid duplicate terminal/loose event
        terminal=[1;1;0];direction=[-1;-1;-1];
    end
    function out=makeTrace(t,v)
        th=v(1,:)';om=v(2,:)';u=zeros(size(th));
        for ii=1:numel(th),u(ii)=fixed_axis_feedback(th(ii),om(ii),g,mode,chartName);end
        out=table(t(:),2*sqrt(2)*abs(sin(th/2)),abs(om),u,th,om,J1*u, ...
            'VariableNames',{'t','eR','ew','u','theta','omega','tau'});
    end
end
function e=physicalError(v)
e=max(2*sqrt(2)*abs(sin(v(1)/2)),abs(v(2)));
end
