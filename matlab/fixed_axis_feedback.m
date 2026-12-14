function u=fixed_axis_feedback(theta,omega,g,mode,chartName)
% Actual reduced angular acceleration for R=exp(theta*hat(e1)), Omega=omega*e1.
% Evaluate the chart only to compute feedback; theta and omega are plant states.
% For diagonal inertia and regulation, tau=J(1,1)*u and Euler's equation
% gives omega_dot=tau/J(1,1). The cross product vanishes on this subspace.
if abs(theta)>=pi || ~isfinite(theta) || ~isfinite(omega)
    u=NaN;return % outside model domain; never wrap or reset
end
if strcmp(chartName,'log')
    H=theta;H1=1;H2=0;
else
    x=2*tan(theta/2);A=1+x*x;E=1+x*x/4;s=A^((g-1)/2);
    d=s*(1+g*x*x)/A;dd=(g-1)*s*x*(3+g*x*x)/A^2;
    H=s*x;H1=d*E;H2=dd*E^2+d*x*E/2;
end
v=auxiliary_law(H,H1*omega,mode);
u=(v-H2*omega^2)/H1;
end
