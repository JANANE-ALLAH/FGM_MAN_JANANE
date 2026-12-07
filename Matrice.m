function [Kg,Mg]=Matrice(COOR,CONN,D,roh,Un)

nelt=size(CONN,1);                       % n des elements de la poutre 
nnoeud=size(COOR,1);                     % n des noeudes de la poutre 
ndl=2;                                   % n des degré de liberté par noeud
NBN=size(CONN(:,:),2);                   % n des noeudes par element 
Kg=zeros(nnoeud*ndl);
Mg=zeros(nnoeud*ndl);
Ue=zeros(ndl*NBN,1);
%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
    for i=1:nelt
    x=COOR(CONN(i,:),1);
    z=COOR(CONN(i,:),2);
    nd=CONN(i,:);
    for I=1:NBN
        for K=1:ndl
            Ue(ndl*(I-1)+K)=Un(ndl*(nd(I)-1)+K);
        end
    end
    [I]=DDL_ELE(nd,ndl);
    [Ke,Me]=Matric_elm(x,z,Ue,D,roh,i);
    [Kg]=MAT_GLOB(Kg,Ke,I);
    [Mg]=MAT_GLOB(Mg,Me,I);
    end
    
    
end