function [Fp,vsig,vteta]=Fnlp(Iordre,Un,dU,CONN,COOR,vsig,vteta,D)

%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
% Calcul des Seconds membres a l ordre Iordre
%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
nelt=size(CONN,1);                           % n des elements de la poutre
nnoeud=size(COOR,1);                         % n des noeudes de la poutre 
ndl=2;                                   % n des degré de liberté par noeud
ndlt=nnoeud*ndl;
NBN=size(CONN(:,:),2);                       %n de noeude par element =8
Nddlpelt=ndl*NBN;
[r,s,w]=GAUSS;
Fp=zeros(ndlt,1);                    % Vec Seconds membres a l ordre Iordre
IDIA_sig=0;
IDIA_teta=0;

for iel=1:nelt                
    F=zeros(Nddlpelt,1);       % initialisation du vecteur élémentaire
    nd(1)=CONN(iel,1);         % 1ér noeud associé à la (iel)-éme element
    nd(2)=CONN(iel,2);         % 2éme noeud associé à la (iel)-éme element
    Ue=zeros(2*NBN,1);
    Up=zeros(2*NBN,1);
    for I=1:NBN
         NO(I)=CONN(iel,I);
         x(I,1)=COOR(NO(I),1);
         z(I,1)=COOR(NO(I),2);
        for K=1:ndl
            Ue(ndl*(I-1)+K)=Un(ndl*(NO(I)-1)+K);
            Up(ndl*(I-1)+K)=dU(ndl*(NO(I)-1)+K,Iordre-1);
        end
    end
    
    for ii= 1:size(r,2)
        [~,G,detJ]=FForme(r(ii),s(ii),x,z);
        
        [Sp,Bj,BrSpr,vteta,vsig]=Spnl(Iordre,G,ndl,Ue,Up,dU,DPG(D,iel,ii),IDIA_sig,IDIA_teta,vteta,vsig,NO);
        F=F+(Bj'*Sp+BrSpr)*detJ*w(ii);
        IDIA_sig=IDIA_sig+3;
        IDIA_teta=IDIA_teta+4;
    end
    
    %Assemplage de Fpnl\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
    
    [I]=DDL_ELE(NO,ndl);
    edof=length(I);
    for i=1:edof
        Fp(I(i),1)=Fp(I(i),1)+F(i,1);
    end
    
end
end
