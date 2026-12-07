function [D,rho]=COMPOR(COOR,CONN,Lz,N_exposant,TYPE_Materiau)
% COMPOR  Loi de comportement (contraintes planes) et masse volumique.
%
%   [D,rho] = COMPOR(COOR,CONN,Lz,N_exposant,TYPE_Materiau)
%
%   TYPE_Materiau : 'MET' acier | 'CRM' zircon (ceramique) |
%                   'FGM' materiau a gradient P-FGM | 'BICOUCHE' acier/zircon
%
%   Sorties
%     MET, CRM        D   : 3x3 (meme D partout)      rho : scalaire
%     FGM, BICOUCHE   D   : 3x3 x npg x nelt          rho : npg x nelt
%                     D(:,:,ig,iel) et rho(ig,iel) sont evalues a la cote z
%                     du point de Gauss ig de l'element iel ; les routines
%                     d'integration les lisent avec DPG.m et RPG.m.
%
%   Loi P-FGM (memoire, chap. 2-3) : fraction volumique de metal
%       V_m(z) = (z/h + 1/2)^N ,  z mesure depuis le plan moyen, |z| <= h/2,
%   donc 0 sur la face inferieure (ceramique pure) et 1 sur la face
%   superieure (metal pur) ; P(z) = V_m*P_metal + (1-V_m)*P_ceramique pour
%   E, nu et rho. Le plan moyen est calcule a partir des coordonnees du
%   maillage (qui va de z = 0 a z = Lz).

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


    case {'FGM','BICOUCHE'}
    [D,rho]=PROPRIETES_Z(COOR,CONN,Lz,N_exposant,TYPE_Materiau);

    otherwise
    warning('PRO_ENTRE CRM OU FGM OU MET OU BICOUCHE');
end

end


function [D,rho]=PROPRIETES_Z(COOR,CONN,Lz,N_exposant,TYPE_Materiau)
% Proprietes evaluees a chaque point de Gauss de chaque element.

rohm=7850;  Em=210E9;  Vm=0.30;     % metal (acier)
rohc=3000;  Ec=150E9;  Vc=0.30;     % ceramique (zircon)
h=Lz;                               % epaisseur

[r,s,~]=GAUSS;
npg=numel(r);
nelt=size(CONN,1);
D=zeros(3,3,npg,nelt);
rho=zeros(npg,nelt);

zmid=(min(COOR(:,2))+max(COOR(:,2)))/2;     % plan moyen

for i=1:nelt
    z=COOR(CONN(i,:),2);
    for in=1:npg
        [N,~,~]=FUNCTION(r(in),s(in));
        Zm=N(1,1:2:end)*z-zmid;             % cote par rapport au plan moyen
        switch TYPE_Materiau
            case 'FGM'
                g=(Zm/h+0.5)^N_exposant;    % fraction volumique de metal
                g=min(max(g,0),1);
            case 'BICOUCHE'
                g=double(Zm>=0);            % acier au-dessus, zircon en dessous
        end
        E=g*Em+(1-g)*Ec;
        V=g*Vm+(1-g)*Vc;
        rho(in,i)=g*rohm+(1-g)*rohc;
        D(:,:,in,i)=(E/(1-V^2))*[1 V 0; V 1 0; 0 0 (1-V)/2];
    end
end

end
