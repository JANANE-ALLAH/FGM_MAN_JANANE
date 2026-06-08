function [dTET,dSS,dU]=ORDER_1(dTET,dSS,COOR,CONN,TETn,dU,D,invKN,SM)



dU(:,1)=invKN*SM;
Ue=0;
[r,s,w]=GAUSS;
nelt=size(CONN,1);
H=[1 0 0 0;0 0 0 1;0 1 1 0];
%--------------------------------------------------------------------------
for i=1:nelt
    x=COOR(CONN(i,:),1);
    z=COOR(CONN(i,:),2);
    nd=CONN(i,:);
    [Ue]=Deplacement(dU(:,1),nd);
    
    for in=1:size(r,2)
        [~,NR,NS]=FUNCTION(r(in),s(in));
        
        J=[NR(1,1:2:end)*x NR(1,1:2:end)*z;     %jacobian
            NS(1,1:2:end)*x NS(1,1:2:end)*z];
        invJ=inv(J);
        DNx=invJ(1,1)*NR+invJ(1,2)*NS;
        DNz=invJ(2,1)*NR+invJ(2,2)*NS;
        G=[DNx(1,:);DNz(1,:);DNx(2,:);DNz(2,:)];
        [A]=AO(TETn(:,in,i));
        %B=(H+A)*G;
        dTET(:,in,i,1)=G*Ue;
        dSS(:,in,i,1)=D*(H+A)*dTET(:,in,i,1);
        
    end
end
end