function [SM_el]=SMELLO(rho,D,x,z,VEG,VEG_p,VEG_pp,a1,a2)
SMG_el=zeros(size(VEG));
SMM_el=zeros(size(VEG));
[r,s,w]=GAUSS;

for in=1:size(r,2)
    
    [N,G,detJ]=FForme(r(in),s(in),x,z);
    TETA=G*VEG;
    U_p=N*VEG_p;
    U_pp=N*VEG_pp;
    H=[1 0 0 0;
       0 0 0 1;
       0 1 1 0];
    [A]=AO(TETA);
    B=(H+A)*G;
    S=D*(H+0.5*A)*TETA;
    SMG_el=SMG_el-B'*S*detJ*w(in);
    SMM_el=SMM_el+rho*N'*(a1*U_p+a2*U_pp)*detJ*w(in);
    
end

SM_el=SMG_el+SMM_el;
