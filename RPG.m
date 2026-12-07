function rg = RPG(rho, iel, ig)
% RPG  Masse volumique au point de Gauss ig de l'element iel.
%
%   rho est produite par COMPOR.m sous l'une des deux formes :
%     - scalaire        materiau homogene (MET, CRM) ;
%     - npg x nelt      materiau gradue (FGM, BICOUCHE) : rho(ig,iel)
%                       evaluee a la cote z du point de Gauss.
%
%   Usage :
%       rg = RPG(rho, iel, ig);

    if isscalar(rho)
        rg = rho;
    else
        rg = rho(ig, iel);
    end
end
