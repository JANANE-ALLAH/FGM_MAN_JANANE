function [fne,dTET,dSS,TETn]=fe_elm(x,z,iel,TETn,dTET,P,dSS,D)


[r,s,w]=GAUSS;
fne=zeros(16,1);
for ipg=1:size(r,2)
    
    [A0]=AO(TETn(:,ipg,iel));
    [~,NR,NS]=FUNCTION(r(ipg),s(ipg));
    
    H=[1 0 0 0;0 0 0 1;0 1 1 0];
    J=[NR(1,1:2:end)*x NR(1,1:2:end)*z;     %jacobian
        NS(1,1:2:end)*x NS(1,1:2:end)*z];
    invJ=inv(J);
    detJ=det(J);
    DNx=invJ(1,1)*NR+invJ(1,2)*NS;         
    DNz=invJ(2,1)*NR+invJ(2,2)*NS;   
    G=[DNx(1,:);DNz(1,:);DNx(2,:);DNz(2,:)];
    Spnl=zeros(3,1);
    fnlintp=zeros(4,1);
   
   for ii=1:P-1
        [Ap_l]=AO(dTET(:,ipg,iel,P-ii));
                 
        Spnl=Spnl+(1/2)*Ap_l*dTET(:,ipg,iel,ii);
        
        fnlintp=fnlintp+(-Ap_l'*dSS(:,ipg,iel,ii));
   end
    
     fne=fne+(G'*fnlintp - G'*(H+A0)'*D*Spnl)*detJ*w(ipg);
    
end
end




