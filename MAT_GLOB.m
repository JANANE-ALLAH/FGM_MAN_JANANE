function [Kg]=MAT_GLOB(Kg,Ke,I)
edof=size(I,2);
for i=1:edof
    for j=1:edof
        Kg(I(i),I(j))=Kg(I(i),I(j))+Ke(i,j);
    end
end
end





