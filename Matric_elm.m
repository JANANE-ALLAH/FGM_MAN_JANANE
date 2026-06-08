function [Ke,Me]=Matric_elm(x,z,Ue,D,roh)

[r,s,w]=GAUSS;
ndl=2;
ndepoin=8;%nombre de noeude par element
Ke=zeros(ndepoin*ndl);
Me=zeros(ndepoin*ndl);
for in=1:size(r,2)
    
   [N,G,detJ]=FForme(r(in),s(in),x,z);
    TETA=G*Ue;
    H=[1 0 0 0;
       0 0 0 1;
       0 1 1 0];
    [A]=AO(TETA);
    B=(H+A)*G;
    S=D*(H+0.5*A)*TETA;
    S_chapeau=[S(1) S(3)  0    0
               S(3) S(2)  0    0
                0    0   S(1) S(3)
                0    0   S(3) S(2)]; 
    %----------------------------------------------------------------------
    Ke=Ke+ (B'*D*B+G'*S_chapeau*G)*detJ*w(in);
    Me=Me+roh*(N')*N*detJ*w(in);
    
end

