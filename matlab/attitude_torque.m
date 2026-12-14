function [tau, Re, we, ue] = attitude_torque(R, Omega, Rd, wd, ud, J, controller, c)
% ATTITUDE_TORQUE  Nominal rigid-body attitude tracking torque (body frame).
% R,Rd map body/desired coordinates to inertial coordinates.
% Omega,wd,ud are body/desired-frame angular rates and desired rate derivative.
% J is the actual SPD inertia matrix. No actuator model or saturation.
% controller: 'FxT:1', 'FxT:0.5', 'Zou', or 'Guan'.
% c>0 scales the reduced error feedback, not the desired trajectory.
if nargin < 8, c = 1; end
Re = Rd.'*R;
ad = Re.'*wd;
we = Omega-ad;
ue = c^2*reducedFeedback(Re,we/c,J,controller);
tau = cross(Omega,J*Omega)+J*(ue+Re.'*ud-cross(we,ad));
end

function u = reducedFeedback(R,w,J,name)
I = eye(3);
if startsWith(name,'FxT:')
    gamma = str2double(extractAfter(name,'FxT:'));
    % Direct Cayley chart and its first and second derivatives.
    x = vee(2*((R-I)/(R+I)));
    A = hat(x); L = I+A/2; M = I-A/2; W = hat(w);
    Q = L*W*M; y = vee(Q);
    bc = vee((Q*W*M-L*W*Q)/2);
    B = 1+x.'*x; s = B^((gamma-1)/2);
    D = s*I+(gamma-1)*s/B*(x*x.');
    b = (gamma-1)*s/B*(2*(x.'*y)*y+(y.'*y)*x) ...
        +(gamma-1)*(gamma-3)*s/B^2*(x.'*y)^2*x;
    xi = s*x; eta = D*y;
    v = -2*sp(xi,.65/1.35)-2.5*sp(eta,.65) ...
        -.8*sp(xi,1.35/.65)-.8*sp(eta,1.35);
    u = vee((L\hat(D\(v-D*bc-b)))/M);
    return
end
% The common benchmark stays strictly inside the positive error-quaternion
% hemisphere. This is a local representative, not a shadow-set switching law.
q0 = sqrt(max(0,1+trace(R)))/2;
if q0 < 1e-6, u = nan(3,1); return; end
q = vee(R)/(2*q0);
switch name
    case 'Zou'
        % Automatica 113 (2020), Eq. (29), derivative-consistent q_e3.
        q = q/(1+q0); beta = 1.5; a1 = .7;
        P = ((1-q.'*q)*I+2*hat(q)+2*q*q.')/4;
        qd = P*w; wb = w+.1*sp(q,beta);
        z = sp(wb,1/a1)+.5^(1/a1)*q; g = (1+q.'*q)/4;
        u = J\(-(2*g+2)*sp(z,.4)-(2*g+2)*sp(z,beta-1+a1)) ...
            -.1*beta*abs(q).^(beta-1).*qd;
    case 'Guan'
        % IEEE TAC 70 (2025), Eq. (31), nominal disturbance gain zero.
        % Eq. (15) inner branch, with boundary-layer thresholds (1e-4, 1e-5) instead of (1e-12, 1e-8).
        e1 = 1e-4; e2 = 1e-5; a = .8; k = 1.4; r = norm(q);
        p1 = .5*(k*(2-2*a)*e1^(2*a-4)+e2*e1^(-3));
        p2 = e1^2+(k*e1^(2*a-2)+e2/e1)/p1;
        if r >= e1
            mu = k*r^(2*a-2)+e2/r;
            dm = k*(2*a-2)*r^(2*a-4)-e2*r^(-3);
        else
            mu = p1*(p2-r^2); dm = -2*p1;
        end
        s = w+mu*q; qd = .5*(q0*I+hat(q))*w;
        q0d = -.5*q.'*w; V = .01*exp(.01/q0^2);
        u = -.5*V^(-.1)*sp(s,.8)-.5*V*sp(s,3) ...
            +.01*q0d/q0^3*s-mu*qd-dm*(q.'*qd)*q;
    otherwise
        error('Unknown controller: %s',name);
end
end
function v = sp(x,p), v = sign(x).*abs(x).^p; end
function A = hat(x), A = [0 -x(3) x(2); x(3) 0 -x(1); -x(2) x(1) 0]; end
function x = vee(A), x = [A(3,2)-A(2,3); A(1,3)-A(3,1); A(2,1)-A(1,2)]/2; end
