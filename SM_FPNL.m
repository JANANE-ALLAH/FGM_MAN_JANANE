function   [FPNL,dTET,TETn]=SM_FPNL(P,dTET,dSS,COOR,CONN,TETn,D)                                        

nnoeud=size(COOR,1);                   % n des noeudes de systeme 
nelt=size(CONN,1);                     % n de element de systeme                   
ndl=2;                                 % n des degré de liberté par noeud 
FPNL=zeros(nnoeud*ndl,1);

for iel=1:nelt
    x=COOR(CONN(iel,:),1);
    z=COOR(CONN(iel,:),2);
    nd=CONN(iel,:); 
    [fne,dTET,dSS,TETn]=fe_elm(x,z,iel,TETn,dTET,P,dSS,D);
    [I]=DDL_ELE(nd,ndl);
    edof=length(I);%size(I,2)
    
    for i=1:edof
    FPNL(I(i),1)=FPNL(I(i),1)+fne(i,1);
    end
end
%---------------------------------------------------condition aux limtes
fixe1(:,1)=find(COOR(:,1)==0);    %les points qui fixe suivant W
fixe1(:,2)=2;
fixe2(:,1)=find(COOR(:,1)==0);    %les points qui fixe suivant U
fixe2(:,2)=1;
fixe=[fixe1;fixe2];

Nddf=size(fixe,1);
for I=1:Nddf
    IP=fixe(I,1);
    dr=fixe(I,2);
    ddl=(IP-1)*ndl+dr;
    FPNL(ddl,1)=0;     
end
end
