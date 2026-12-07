function Dg = DPG(D, iel, ig)
% DPG  Matrice de comportement au point de Gauss ig de l'element iel.
%
%   D est produite par COMPOR.m sous l'une des deux formes :
%     - 3x3                 materiau homogene (MET, CRM) : meme D partout ;
%     - 3x3 x npg x nelt    materiau gradue (FGM, BICOUCHE) : D(:,:,ig,iel)
%                           evaluee a la cote z du point de Gauss.
%
%   Usage :
%       Dg = DPG(D, iel, ig);

    if ndims(D) == 2
        Dg = D;
    else
        Dg = D(:, :, ig, iel);
    end
end
