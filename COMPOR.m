function [D,rho]=COMPOR(COOR,CONN,Lz,N_exposant,TYPE_Materiau)


% CRM:ciramique \ MET:metal \FGM:mat�riau gradue

switch TYPE_Materiau
    case 'MET'
    rho=7850;
    Em=210e9;
    Vm=0.3;
    D=(Em/(1-Vm^2))*[1 Vm 0; Vm 1 0;0 0 (1-Vm)/2];
   
    
    case'CRM'
    rho=3000;
    Ec=150E9;
    Vc=0.3;
    D=(Ec/(1-Vc^2))*[1 Vc 0; Vc 1 0;0 0 (1-Vc)/2];
    
    
    case'FGM'
    D=0;
   nelt=size(CONN,1);
for i=1:nelt
    z=COOR(CONN(i,:),2);
    [r,s,~]=GAUSS;
    for in=1:size(r,2)
        [N,~,~]=FUNCTION(r(in),s(in));
        Z=N(1,1:2:end)*z;         %le varible z
        rohm=7850;                % densite volumique de metal(acie)
        rohc=3000;                % densite volumique de ceramique(zroc)
        Em=210E9;                 % module de young pour le metale(acie)
        Ec=150E9;                 % module de young pour le ceramique(zroc)
        Vm=0.30;                  %ceifficient de poisson pour le metal
        Vc=0.30;                  %ceifficient de poisson pour ceramique
        h=Lz;
        g=(Z/h+0.5).^N_exposant;        %la fraction volmique g variable
        E=g*Em+(1-g)*Ec;
        V=g*Vm+(1-g)*Vc;
        rho=g*rohm+(1-g)*rohc;
        D=D+(E/(1-V^2))*[1 V 0; V 1 0;0 0 (1-V)/2];

    end
end

    case 'BICOUCHE'
    % Composite bi-couche (sandwich) Acier (z>=0) / Zircon (z<0)
    % Reproduit le cas de la Figure 3.8/3.9 du memoire (Chapitre 3)
    D=0;
    rho=0;
    nelt=size(CONN,1);
    rohm=7850;  Em=210E9;  Vm=0.30;     % Acier (moitie superieure)
    rohc=3000;  Ec=150E9;  Vc=0.30;     % Zircon (moitie inferieure)
    for i=1:nelt
        z=COOR(CONN(i,:),2);
        [r,s,~]=GAUSS;
        for in=1:size(r,2)
            [N,~,~]=FUNCTION(r(in),s(in));
            Z=N(1,1:2:end)*z;
            if Z>=0
                E=Em;  V=Vm;  rho_loc=rohm;
            else
                E=Ec;  V=Vc;  rho_loc=rohc;
            end
            D=D+(E/(1-V^2))*[1 V 0; V 1 0;0 0 (1-V)/2];
            rho=rho+rho_loc;
        end
    end

    otherwise
    warning('PRO_ENTRE CRM OU FGM OU MET OU BICOUCHE');
end

end