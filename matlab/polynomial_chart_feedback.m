function u=polynomial_chart_feedback(R,w,B,beta,mode)
% Physical feedback at the CURRENT R,w. The chart is evaluated, never integrated.
I=eye(size(R));m=numel(w);
if rcond(R+I)<1e-13,u=nan(m,1);return;end
x=vee_basis(2*((R-I)/(R+I)),B);A=hat_basis(x,B);
L=I+A/2;M=I-A/2;W=hat_basis(w,B);Q=L*W*M;y=vee_basis(Q,B);
bC=vee_basis((Q*W*M-L*W*Q)/2,B);
D=(1+beta*(x'*x))*eye(m)+2*beta*(x*x');
xi=(1+beta*(x'*x))*x;eta=D*y;
b=D*bC+beta*(4*(x'*y)*y+2*(y'*y)*x);
v=auxiliary_law(xi,eta,mode);
u=vee_basis((L\hat_basis(D\(v-b),B))/M,B);
end
