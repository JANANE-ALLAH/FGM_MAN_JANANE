
function    [dTET,dSS,dU]=OrdreP(P,COOR,CONN,dU,dTET,dSS,D,FPNL,KN,KT,invKN,TETn)


       
dU(:,P)=invKN*((KN-KT)*dU(:,P-1)-FPNL);
nelt=size(CONN,1);
[r,s,w]=GAUSS;

for i=1:nelt
    x=COOR(CONN(i,:),1);
    z=COOR(CONN(i,:),2);
    nd=CONN(i,:);
    [Ue]=Deplacement(dU,nd);
    
    
    for ipg=1:size(r,2)
        
        
        %en chaque point de gouss
        [~,NR,NS]=FUNCTION(r(ipg),s(ipg));
        J=[NR(1,1:2:end)*x NR(1,1:2:end)*z ;
            NS(1,1:2:end)*x NS(1,1:2:end)*z];
        invJ=inv(J);
        H=[1 0 0 0;0 0 0 1;0 1 1 0];
        DNx=invJ(1,1)*NR+invJ(1,2)*NS;         %
        DNz=invJ(2,1)*NR+invJ(2,2)*NS;
        G=[DNx(1,:);DNz(1,:);DNx(2,:);DNz(2,:)];
        
        [A0]=AO(TETn(:,ipg,i));
        B=(H+A0)*G;
        Spnl=zeros(3,1);
      
        for im=1:P-1
            
            [Ap_l]=AO(dTET(:,ipg,i,P-im));
            Spnl=Spnl+(1/2)*D*Ap_l*dTET(:,ipg,i,im); %..?????
            
        end
        
     
        dTET(:,ipg,i,P)=G*Ue(:,P);
        dSS(:,ipg,i,P)= D*B*Ue(:,P)+Spnl;
        
        
        
    end
end
end