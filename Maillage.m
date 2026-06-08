
function [COOR,CONN]=Maillage(nx,nz,Lx,Lz)

%------------------------------------------------------------les coordonnes
dx=Lx/(nx-1);
dz=Lz/(nz-1);
COOR=zeros(nx*nz-(nx-1)*(nz-1)/4,2);
for j=1:2:nz
    for i=1:nx
        k=(j-1)*(nx-1)/2+(j-1)*((nx-1)/4+1)+i;
        COOR(k,1)=(i-1)*dx;
        COOR(k,2)=(j-1)*dz;
    end
end
for jj=2:2:nz
    for ii=1:(nx-1)/2+1
        m=(jj-2)*((nx-1)/2+1)+(jj-2)*(nx-1)/4+nx+ii;
        COOR(m,1)=2*(ii-1)*dx;
        COOR(m,2)=(jj-1)*dz;
    end
end
% ---------------------------------------------------------les connnectivtés
CONN=zeros((nx-1)*(nz-1)/4,8);
ne=0;
for j=1:(nz-1)/2
    for i=1:(nx-1)/2
        N1x=nx-1;
        N2x=(nx-1)/2;
        ne=ne+1; CONN(ne,:)=[(j-1)*(N1x+N2x+2)+(i-1)*2+1 (j-1)*(N1x+N2x+2)+(i-1)*2+2 (j-1)*(N1x+N2x+2)+(i-1)*2+3 (j-1)*(N1x+N2x+2)+nx+i+1 j*(nx+N2x+1)+2*i+1 j*(nx+N2x+1)+2*i j*(nx+N2x+1)-1+2*i (j-1)*(nx+(nx-1)/2+1)+nx+i];
    end
end
%----------------------------------------------------------tracer la figure
% figure
% hold on
% trisurf(CONN,COOR(:,1),COOR(:,2),0*COOR(:,2))
% plot(COOR(CONN(:),1),COOR(CONN(:),2),'.')
% axis equal
end


