function [Ue]=Deplacement(dU,nd)
for k=1:size(nd,2)
    Ue(2*k-1,:)=dU((nd(k)-1)*2+1,:);
    Ue(2*k,:)  =dU((nd(k)-1)*2+2,:); 
end
end