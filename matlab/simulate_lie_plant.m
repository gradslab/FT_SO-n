function [trace,info]=simulate_lie_plant(R,O,B,plant,opt)
% Direct adaptive RKMK4 for SO(n) x R^m. The plant callback calculates actual
% input and applies it to the mechanical equations at EVERY RK stage.
% Accepted attitude = R_base*expm(hat(chi)); no projection or normalization.
% With step doubling, the two half-step states are kept. Error control is
% heuristic for non-Lipschitz dynamics (not a smooth-order guarantee).
% A numerical entry event terminates FT/FxT trials. No synthetic continuation.
n=size(R,1);m=numel(O);t=0;h=opt.maxStep;count=0;reject=0;
D=zeros(4096,7);j=1;D(j,:)=observe(t,R,O);status='horizon';
if opt.entry>0 && max(D(j,2:3))<=opt.entry,status='entry';end
for it=1:opt.maxTrials
    if strcmp(status,'entry')||t>=opt.maxTime,break;end
    h=min([h,opt.maxStep,opt.maxTime-t]);
    if h<opt.minStep,status='min_step';break;end
    [Rf,Of,ok1]=step(t,R,O,h);
    [Rm,Om,ok2]=step(t,R,O,h/2);
    if ok2,[Rn,On,ok3]=step(t+h/2,Rm,Om,h/2);else,ok3=false;end
    if ~(ok1&&ok2&&ok3),h=h*.25;reject=reject+1;continue;end
    err=max(norm(Rf-Rn,'fro')/(15*(opt.atol+opt.rtol)), ...
        norm(Of-On)/(15*(opt.atol+opt.rtol*max([norm(O),norm(On),.01]))));
    if ~isfinite(err),err=1e8;end
    fac=min(2,max(.1,.9*max(err,1e-12)^(-.2)));
    if err>1,h=h*fac;reject=reject+1;continue;end
    count=count+1;
    % Store accepted half-step samples; localize first detected entry by
    % additional Lie steps, not interpolation of attitude matrix entries.
    for half=1:2
        if half==1,ta=t;Ra=R;Oa=O;tb=t+h/2;Rb=Rm;Ob=Om;
        else,ta=t+h/2;Ra=Rm;Oa=Om;tb=t+h;Rb=Rn;Ob=On;end
        q=observe(tb,Rb,Ob);
        if opt.entry>0 && max(q(2:3))<=opt.entry
            lo=0;hi=h/2;
            for kk=1:30
                hm=(lo+hi)/2;[Rx,Ox,ok]=step(ta,Ra,Oa,hm);
                if ~ok,break;end
                ox=observe(ta+hm,Rx,Ox);
                if max(ox(2:3))<=opt.entry,hi=hm;else,lo=hm;end
            end
            [Rx,Ox,ok]=step(ta,Ra,Oa,hi);
            if ok,q=observe(ta+hi,Rx,Ox);end
            status='entry';
        end
        j=j+1;if j>size(D,1),D(2*size(D,1),7)=0;end
        D(j,:)=q;
        if strcmp(status,'entry'),break;end
    end
    if strcmp(status,'entry'),break;end
    t=t+h;R=Rn;O=On;h=h*fac;
end
if strcmp(status,'horizon')&&D(j,1)<opt.maxTime-1e-9,status='incomplete';end
trace=array2table(D(1:j,:),'VariableNames',{'t','attitude_error','rate_error', ...
    'input_norm','chart_margin','orthogonality_error','det_error'});
info=struct('status',status,'accepted',count,'rejected',reject);
if ~ismember(status,{'entry','horizon'}),warning('Lie plant integration: %s',status);end
    function q=observe(tt,Rv,Ov)
        [~,Re,we,input]=plant(tt,Rv,Ov);
        q=[tt,norm(Re-eye(n),'fro'),norm(we),norm(input),min(svd(eye(n)+Re)), ...
            norm(Rv'*Rv-eye(n),'fro'),det(Rv)-1];
    end
    function [Rn,On,ok]=step(tt,Rb,Ob,hh)
        z=[zeros(m,1);Ob];Rn=Rb;On=Ob;ok=false;
        k1=stage(tt,Rb,z);if any(~isfinite(k1)),return;end
        k2=stage(tt+hh/2,Rb,z+hh*k1/2);if any(~isfinite(k2)),return;end
        k3=stage(tt+hh/2,Rb,z+hh*k2/2);if any(~isfinite(k3)),return;end
        k4=stage(tt+hh,Rb,z+hh*k3);if any(~isfinite(k4)),return;end
        z=z+hh*(k1+2*k2+2*k3+k4)/6;
        if any(~isfinite(z))||norm(z(1:m))>.5,return;end
        Rn=Rb*expm(hat_basis(z(1:m),B));On=z(m+1:end);
        ok=all(isfinite(Rn(:)))&&all(isfinite(On));
    end
    function dz=stage(tt,Rb,z)
        a=z(1:m);w=z(m+1:end);
        if any(~isfinite(z))||norm(a)>.5,dz=nan(2*m,1);return;end
        A=hat_basis(a,B);Rv=Rb*expm(A);
        [dw,~,~,~]=plant(tt,Rv,w);
        dz=[rightJacInv(A,a,w);dw];
    end
    function v=rightJacInv(A,a,w)
        if n==3
            r=norm(a);
            if r<1e-3,d=1/12+r^2/720+r^4/30240;else,d=(1-.5*r/tan(.5*r))/r^2;end
            v=w+.5*cross(a,w)+d*cross(a,cross(a,w));
        else
            % Exact right Jacobian in the chosen Lie algebra basis, via
            % the spectrum of i*ad_A (Hermitian for the invariant metric).
            ad=zeros(m);
            for kk=1:m,ad(:,kk)=vee_basis(A*B(:,:,kk)-B(:,:,kk)*A,B);end
            [V,Dh]=eig(1i*(ad-ad')/2);lambda=real(diag(Dh));
            q=lambda/2;s=ones(m,1);ii=abs(q)>1e-8;s(ii)=sin(q(ii))./q(ii);
            s(~ii)=1-q(~ii).^2/6;
            % Jr=V diag(exp(i*lambda/2)*sin(lambda/2)/(lambda/2)) V'.
            v=real(V*((V'*w)./(exp(1i*q).*s)));
        end
    end
end
