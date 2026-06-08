
function [Fg]=force(Lx,COOR,Fx,Fy)
nnoeud=size(COOR,1);
ndl=2;
% i=find(COOR(:,1)==Lx & COOR(:,2)==0);
i=find(COOR(:,1)==Lx);
ii=i(end,:);%la dernier point x=Lx 
Fg=zeros(nnoeud*ndl,1);
Fg(2*ii-1)=Fx;
Fg(2*ii)=Fy;
% co=Lz/(nz-1);                                  %coefficient de contrainte
end
