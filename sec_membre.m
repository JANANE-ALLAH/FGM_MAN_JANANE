function [SM]=sec_membre(F,Un,Vn,An,D,rho,CONN,COOR,a1,a2)

%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\%
%                       Calcul de second membre                           %
%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
nelt=size(CONN,1);                       % n de element de systeme
nnoeud=size(COOR,1);                     % n des noeudes de systeme
ndl=2;                                   % n des degré de liberté par noeud
ndlt=nnoeud*ndl;
SM=zeros(ndlt,1);
NBN=8;
 for IM=1:nelt 
   
  VEG=zeros(14,1);
  VEG_p=zeros(14,1);
  VEG_pp=zeros(14,1);
  for I=1:NBN 
   NO(I)= CONN(IM,I);  
  x(I,1)=COOR(CONN(IM,I),1);
  z(I,1)=COOR(CONN(IM,I),2);
          for K=1:ndl
            VEG(ndl*(I-1)+K)=Un(ndl*(NO(I)-1)+K);
            VEG_p(ndl*(I-1)+K)=Vn(ndl*(NO(I)-1)+K);
            VEG_pp(ndl*(I-1)+K)=An(ndl*(NO(I)-1)+K);
          end
  end    

 %\\\\\\\\\\\\\\\\\\\\\\\\///// CALCUL DE SM ELEM ////\\\\\\\\\\\\\\\\\\\\\
 [SM_el]=SMELLO(rho,D,x,z,VEG,VEG_p,VEG_pp,a1,a2,IM); 
 %\\\\\\\\\\\\\\////// ASSEMBLAGE DE LA MAT. RIGID. ELEM. ///\\\\\\\\\\\\\\       
    [I]=DDL_ELE(NO,ndl);
    edof=length(I);
    for i=1:edof
    SM(I(i),1)=SM(I(i),1)+SM_el(i,1);
    end

 end
SM=SM+F;