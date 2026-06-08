function [I]=DDL_ELE(nd,ndl)
k=1;

%ndl est la n de degre de librete 
for i=1:size(nd,2)
    kk=(nd(i)-1)*ndl;
    for j=1:ndl
        I(k)=kk+j;
        k=k+1;
    end
end