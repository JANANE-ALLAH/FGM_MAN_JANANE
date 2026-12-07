%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\%
%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\  DYNAMIQUE NON LINEAR :POUTRE 2D  \\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\%
%\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\%
%%
clear all;clc ;close all;
%--------------------------------------------------------------|les donnes géometrique|----------------------------------------------------------
nx=47;                                         %nombre des noeuds suivant x
nz=5;                                          %nombre des noeuds suivant z
Lx=10;                                               %la langueur suivant x
Lz=1;                                                %la langueur suivant z
[COOR,CONN]=Maillage(nx,nz,Lx,Lz);
nelt=size(CONN,1);               % n des elements de la poutre
ndl=2;                           % n de degré de librté par neoud
nnoeud=size(COOR,1);             % n des noeudes de la poutre 
ndlt=nnoeud*ndl;                 % n de degré de liberté total de la poutre
fix=find(COOR(:,1)==0);          % encastre en x=0 et libre a x=Lx 
%-------------------------------------------------------------|loi de comportement|---------------------------------------------------------------
TYPE_Materiau='FGM'    ;% CRM:ciramique \ MET:metal \FGM:matériau gradue
N_exposant=2           ;%  le reglage de profiel de materiau FGM 
[D,rho]=COMPOR(COOR,CONN,Lz,N_exposant,TYPE_Materiau);
%--------------------------------------------------------------|les donnes Newmark |--------------------------------------------------------------
psi=10^(-6);% LA TOLERANCE 
dt=2*10^(-4) ;% PAS DE TEMPS         
t=dt;     
Tmax=2.0    ;%TEMPS FINAL EN SECONDE              
P= 11       ;%ORDER DE TRANCATUR       
%--------------------------------------------------------------|l'intialis|----------------------------------------------------------------------
[bo,b1,b2,ao,a1,a2,fin,dU,Vn,Un,nsig,nteta]=intial(dt,nnoeud,ndl,P,nelt);
%--------------------------------------------------------------|les matrices|--------------------------------------------------------------------
[Kg,Mg]=Matrice(COOR,CONN,D,rho,Un);
Fx=0      ;Fz=-1e7       ;   % N ; -1.5e8 (version d'origine) etait calibre sur la rigidite FGM erronee de COMPOR
[F]=force(Lx,COOR,Fx,Fz);
KN=ao*Mg+Kg;
[KN,Fg]=CoLimte(KN,F,fix);
%===================== Conditions initiales ========================
[Kg,~]=CoLimte(Kg,F,fix);
[Mg,~]=CoLimte(Mg,F,fix);
An=(Mg\(F-Kg*Un));
invKN=inv(KN);
%-=============================================================|Boucle de temps|================================================================-%
ipas=1;
Npas=Tmax/dt;
Npas_MAN=1;
while (t<Tmax & ipas <= Npas)
    if fin==0
    t=t+dt;
    end
    
    fprintf('-----| \t%6f\n')
    fprintf('|ipas------>> = %6f\n',ipas)
    fprintf('  \t%6f\n')
    
    [Kg,Mg]=Matrice(COOR,CONN,D,rho,Un);
    KT=ao*Mg+Kg;
    %-----------------------------------
    ....second mmebre SM
        %-------------------------------
    lamda=sin(15*t);
    Fg=lamda*F;
    [SM]=sec_membre(Fg,Un,Vn,An,D,rho,CONN,COOR,a1,a2);
    %-----------------------------------
    ....Taylor 1ere order
        %-------------------------------
    [KT,SM]=CoLimte(KT,SM,fix);
    dU(:,1)=invKN*SM;
    
    %-----------------------------------
    ....Taylor P eme order  P >=2
        %-------------------------------
    vsig=zeros(nsig,P);%CONTARAINT S
    vteta=zeros(nteta,P);%TETA 
    Fpnl=zeros(ndlt,P+1);
    for I_ordre=2:P+1
        [Fp,vsig,vteta]=Fnlp(I_ordre,Un,dU,CONN,COOR,vsig,vteta,D);
        [~,Fp]=CoLimte(KN,Fp,fix);
        Fpnl(:,I_ordre)=-Fp;
        dU(:,I_ordre)=invKN*((KN-KT)*dU(:,I_ordre-1)+Fpnl(:,I_ordre));
    end
    %-----------------------------------
    ....le rayon de convergent
        %-------------------------------
    NJ=P+1;
    XP=Fpnl(:,NJ)'*Fpnl(:,NJ);
    while (XP == 0)
        NJ=NJ-1;
        XP=Fpnl(:,NJ)'*Fpnl(:,NJ);
    end
    if(NJ == 2)
        %      amax=1;
       amax=0.9;
    else
        XP=sqrt(XP);
        amax=(psi*(1/XP))^(1/(NJ+1));
    end

        fprintf('-----| \t%6f\n')
        fprintf('---------------------------------amax------>> = %6f\n',amax)
        fprintf('\t%6f\n')
    %-----------------------------------
    ....Technique de continution
        %-------------------------------
    if amax>=1
        U=Un;
        for i=1:P
            U=U+dU(:,i);
        end
        
        Sol_U(ipas,:) = U';
        A(:,ipas) = ao*(U-Un)-a1*Vn-a2*An;
        V(:,ipas) = bo*Vn+b1*An+b2*A(:,ipas);
        
        Un=U;
        Vn=V(:,ipas);
        An=A(:,ipas);
        
        [RES]=residuVec(CONN,COOR,D,rho,Un,An);
        RES=RES-Fg;
        [~,RES]=CoLimte(KT,RES,fix);
        NRES=norm(RES);
        
        if norm(Fg)>=1
            NRES=NRES/(Fg'*Fg);
        end
        
        Sol_RES(ipas)=log10(NRES);
        temps(ipas)=t;
        fin=0;
        a_max(ipas)=amax;
        Sol_lambda(ipas)=lamda;
        ipas=ipas+1;
    elseif fin==0
%         pause
        fin=1;
        KN=KT;
        invKN=inv(KN);
        Npas_MAN=Npas_MAN+1;
    else
        disp ('\\======  boucle infini  ======//')
        break
    end
    
    
    
    
end %fin de la boucle de temps  

%%
plot(temps,Sol_RES,'r')
legend('Resdus (MAN)')
i=find(COOR(:,1)==Lx & COOR(:,2)==0);
U1=Sol_U(:,2*i-1);
U2=Sol_U(:,2*i);
figure(2)
plot(temps,U1)
legend('Déplacement suivant x :U (MAN)')
figure(3)
plot(temps,U2)
legend('Déplacement suivant z :W  (MAN)')
