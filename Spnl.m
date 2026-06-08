function [Sp,Bj,BrSpr,vteta,vsig]=Spnl(Iordre,G,Nddlpn,VEG,VEGp,Vp,D,IDIA_sig,IDIA_teta,vteta,vsig,nd)

NBN=8;
Sp=zeros(3,1);
BrSpr=zeros(size(VEG));
TETA=G*VEG;
H=[1 0 0 0;0 0 0 1;0 1 1 0];
[A]=AO(TETA);
Bj=(H+A)*G;
%--------------------------------------------------------------------------
V4=G*VEGp;
V3=D*Bj*VEGp;
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %       stockage
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:4
    vteta(i+IDIA_teta,Iordre-1) = V4(i);
end
%
for i=1:3
    vsig(i+IDIA_sig,Iordre-1) = vsig(i+IDIA_sig,Iordre-1)+V3(i);
end

for ir=1:Iordre-1                                                         
    %  = = = = = = = = = = Extraction pour chaque ordre ir = = = = = = =%!
    teta_r=zeros(4,1);                                                      
    teta_pr=zeros(4,1);
    sig_r=zeros(3,1);                                                       
    sig_pr=zeros(3,1);
    V_r=zeros(size(VEG));                                                        
    V_pr=zeros(size(VEG));
    for I=1:NBN                                                         
        for K=1:Nddlpn                                                       
            V_r(Nddlpn*(I-1)+K)=Vp(Nddlpn*(nd(I)-1)+K,ir);                    
            V_pr(Nddlpn*(I-1)+K)=Vp(Nddlpn*(nd(I)-1)+K,Iordre-ir);            
        end                                                                
    end                                                                 
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -%!
    for i=1:4                                                            %!
        teta_r(i)=vteta(IDIA_teta+i,ir);                                 %!
        teta_pr(i)=vteta(IDIA_teta+i,Iordre-ir);                         %!
    end                                                                  %!
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - %!
    for i=1:3                                                            %!
        sig_r(i)=vsig(IDIA_sig+i,ir);                                    %!
        sig_pr(i)=vsig(IDIA_sig+i,Iordre-ir);                            %!
    end                                                                  %!
    %=====================================================================!
    Ar=AO(teta_r);
    Br=Ar*G;
    % = = = = = = = = = S_p S_pr = = = = = = = = = = = = = = = = = = = = =!
    Sp=Sp+D*(0.5*Br)*V_pr;       %!
    BrSpr=BrSpr+Br'*sig_pr;      %!
end
end