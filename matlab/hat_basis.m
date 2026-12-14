function A=hat_basis(x,B)
A=zeros(size(B,1));
for k=1:numel(x),A=A+x(k)*B(:,:,k);end
end
