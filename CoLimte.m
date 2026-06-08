function [Kg,Fg]=CoLimte(Kg,Fg,fix)
l=1;
for i=1:size(fix,1)
    nd=fix(i);
    ddlfix(l,1)=2*nd-1;
    ddlfix(l+1,1)=2*nd;
    l=l+2;
    
end
Ndn=size(ddlfix,1);                  % size(ddlfix,1)commbien de degré de liberté des noeudes fixé
for i=1:Ndn
    k=ddlfix(i);
    Kg(k,:)=0;   
    Kg(:,k)=0;   
    Kg(k,k)=1;   
    
    Fg(k,1)=0;  
end