function [RES] = residuVec(CONN, COOR, D, rho, Un, An)
% RESIDUVEC  Calcul du vecteur résidu de l'équation dynamique non linéaire.
%
%   [RES] = residuVec(CONN, COOR, D, rho, Un, An)
%
%   Retourne RES = M*An + F_int(Un), assemblé sur toute la structure.
%   Le driver soustrait ensuite la force externe : RES = RES - Fg.
%
%   Entrées :
%     CONN : connectivités (nelt x 8) — éléments Q8
%     COOR : coordonnées (nnoeud x 2)
%     D    : matrice de comportement fournie par COMPOR (3x3 ou 3x3xnpgxnelt, voir DPG)
%     rho  : masse volumique fournie par COMPOR (scalaire ou npgxnelt, voir RPG)
%     Un   : vecteur déplacement au pas n   (ndlt x 1)
%     An   : vecteur accélération au pas n  (ndlt x 1)
%
%   Sortie :
%     RES  : vecteur résidu (ndlt x 1)
%
%   Conformité : équation (3.22) du mémoire (Chapitre 3).

nelt   = size(CONN, 1);
nnoeud = size(COOR, 1);
ndpn   = 2;
ndlt   = nnoeud * ndpn;
nnel   = 8;
RES    = zeros(ndlt, 1);

[r, s, w] = GAUSS;
npg = size(r, 2);
H   = [1 0 0 0;
       0 0 0 1;
       0 1 1 0];

for iel = 1:nelt
    RR    = zeros(ndpn*nnel, 1);
    VEG   = zeros(ndpn*nnel, 1);
    VEGpp = zeros(ndpn*nnel, 1);
    NO    = zeros(1, nnel);
    x     = zeros(nnel, 1);
    z     = zeros(nnel, 1);

    for I = 1:nnel
        NO(I)  = CONN(iel, I);
        x(I,1) = COOR(NO(I), 1);
        z(I,1) = COOR(NO(I), 2);
        for K = 1:ndpn
            VEG(ndpn*(I-1)+K)   = Un(ndpn*(NO(I)-1)+K);
            VEGpp(ndpn*(I-1)+K) = An(ndpn*(NO(I)-1)+K);
        end
    end

    for IG = 1:npg
        [N, G, detJ] = FForme(r(IG), s(IG), x, z);
        TETA = G * VEG;
        Dg   = DPG(D, iel, IG);
        rg   = RPG(rho, iel, IG);
        A    = AO(TETA);
        B    = (H + A) * G;
        S    = Dg * (H + 0.5*A) * TETA;
        M1   = rg * (N') * N;
        RR   = RR + (M1*VEGpp + B'*S) * detJ * w(IG);
    end

    [I] = DDL_ELE(NO, ndpn);
    edof = length(I);
    for i = 1:edof
        RES(I(i), 1) = RES(I(i), 1) + RR(i, 1);
    end
end

end
