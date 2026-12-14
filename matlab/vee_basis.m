function x=vee_basis(A,B)
x=zeros(size(B,3),1);
for k=1:numel(x),x(k)=.5*sum(sum(B(:,:,k).*A));end
end
