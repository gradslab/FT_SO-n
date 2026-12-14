function B=skew_basis(n)
% Orthonormal basis for <A,B>=tr(A'*B)/2.
m=n*(n-1)/2;B=zeros(n,n,m);
if n==3
    B(:,:,1)=[0 0 0;0 0 -1;0 1 0];B(:,:,2)=[0 0 1;0 0 0;-1 0 0];B(:,:,3)=[0 -1 0;1 0 0;0 0 0];
else
    k=0;
    for i=1:n
        for j=i+1:n,k=k+1;B(j,i,k)=1;B(i,j,k)=-1;end
    end
end
end
