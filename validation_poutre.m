function R = validation_poutre(TYPE, N)
% VALIDATION_POUTRE  Cas de validation lineaire du solveur Q8 contre la
%                    theorie des poutres (Timoshenko / Euler-Bernoulli).
%
%   Poutre encastree-libre (Lx = 10 m, Lz = 1 m, largeur 1 m, contraintes
%   planes), maillage du cas par defaut (nx = 47, nz = 5). On compare :
%     1) la fleche statique sous une petite force en bout (reponse lineaire),
%     2) la premiere frequence propre.
%   La reference est la formule exacte pour la fleche statique, et un modele
%   1D de Timoshenko tres fin (400 elements) pour la frequence.
%
%   Le calcul 2D utilise les memes routines que PRO_FGM.m :
%   Maillage, COMPOR, Matrice, force, CoLimte.
%
%   Les rigidites de reference sont calculees ICI, par integration du profil
%   de materiau sur l'epaisseur, independamment de COMPOR.m :
%       EA = int E dz ,  z_n = int E z dz / EA ,  EI = int E (z-z_n)^2 dz ,
%       kGA = kappa * int G dz ,  rhoA = int rho dz ,  rhoI = int rho (z-z_n)^2 dz.
%
%   Usage :
%       R = validation_poutre;              % acier ('MET')
%       R = validation_poutre('FGM', 2);    % P-FGM, exposant N = 2
%       R = validation_poutre('BICOUCHE');  % acier au-dessus / zircon en dessous

    if nargin < 1, TYPE = 'MET'; end
    if nargin < 2, N = 0; end

    Lx = 10;  Lz = 1;  nx = 47;  nz = 5;  b = 1;
    nu = 0.3;
    kappa = 10*(1+nu)/(12+11*nu);                % Cowper, section rectangulaire
    Em = 210e9;  rm = 7850;                      % acier
    Ec = 150e9;  rc = 3000;                      % zircon

    % ---------------- profil de materiau (reference, independant de COMPOR) ----
    switch TYPE
        case 'MET',      Vm = @(z) ones(size(z));
        case 'CRM',      Vm = @(z) zeros(size(z));
        case 'FGM',      Vm = @(z) (z/Lz + 0.5).^N;
        case 'BICOUCHE', Vm = @(z) double(z >= 0);
        otherwise,       error('validation_poutre:type', 'TYPE inconnu : %s', TYPE);
    end
    Ez   = @(z) Vm(z)*Em + (1-Vm(z))*Ec;
    rhoz = @(z) Vm(z)*rm + (1-Vm(z))*rc;
    opt  = {'AbsTol', 1e-3, 'RelTol', 1e-10};    % integrandes de l'ordre de 1e11
    if strcmp(TYPE, 'BICOUCHE')                  % discontinuite en z = 0
        I1 = @(f) integral(f, -Lz/2, 0, opt{:}) + integral(f, 0, Lz/2, opt{:});
    else
        I1 = @(f) integral(f, -Lz/2, Lz/2, opt{:});
    end
    EA   = b*I1(@(z) Ez(z));
    zn   = b*I1(@(z) Ez(z).*z) / EA;
    EI   = b*I1(@(z) Ez(z).*(z-zn).^2);
    kGA  = kappa*b*I1(@(z) Ez(z)/(2*(1+nu)));
    rhoA = b*I1(@(z) rhoz(z));
    rhoI = b*I1(@(z) rhoz(z).*(z-zn).^2);

    % ---------------- modele 2D Q8 (routines du depot) ----------------
    [COOR, CONN] = Maillage(nx, nz, Lx, Lz);
    nnoeud = size(COOR,1);  ndlt = 2*nnoeud;
    fix = find(COOR(:,1) == 0);
    [D, rho] = COMPOR(COOR, CONN, Lz, N, TYPE);
    [K, M] = Matrice(COOR, CONN, D, rho, zeros(ndlt,1));   % U = 0 : matrices lineaires

    % 1) fleche statique sous une petite force en bout
    P = -1e6;                                    % N
    F = force(Lx, COOR, 0, P);
    [Kc, Fc] = CoLimte(K, F, fix);
    U = Kc \ Fc;
    i_bout = find(abs(COOR(:,1) - Lx) < 1e-9);
    [~, ordre] = sort(COOR(i_bout,2));  i_bout = i_bout(ordre);   % 5 noeuds, z croissant
    w_2D = U(2*i_bout)' * [1 4 2 4 1]'/12;       % fleche moyenne sur l'epaisseur (Simpson)

    % 2) premiere frequence propre (ddl encastres retires)
    ddl_fix = sort([2*fix - 1; 2*fix]);
    libre = setdiff(1:ndlt, ddl_fix);
    lam = eig(K(libre,libre), M(libre,libre));
    lam = sort(real(lam(lam > 0)));
    f_2D = sqrt(lam(1))/(2*pi);

    % ---------------- references poutre ----------------
    w_EB = P*Lx^3/(3*EI);
    w_T  = w_EB + P*Lx/kGA;
    f_EB = 1.875104068711961^2/(2*pi) * sqrt(EI/(rhoA*Lx^4));
    f_T  = timoshenko_1D(EI, kGA, rhoA, rhoI, Lx, 400);

    % ---------------- bilan ----------------
    fprintf('\nValidation lineaire : poutre %s', TYPE);
    if strcmp(TYPE, 'FGM'), fprintf(' (N = %g)', N); end
    fprintf(', %d noeuds Q8, %d ddl\n', nnoeud, ndlt);
    fprintf('  EI = %.4e N.m^2, plan neutre a z = %+.4f m (plan moyen = 0)\n', EI, zn);
    fprintf('                          Q8 (2D)       Timoshenko    ecart     Euler-Bernoulli\n');
    fprintf('  fleche en bout (mm)    %10.4f    %10.4f    %+6.2f %%   %10.4f\n', ...
            1e3*w_2D, 1e3*w_T, 100*(w_2D/w_T - 1), 1e3*w_EB);
    fprintf('  1re frequence (Hz)     %10.4f    %10.4f    %+6.2f %%   %10.4f\n', ...
            f_2D, f_T, 100*(f_2D/f_T - 1), f_EB);

    R = struct('w_2D', w_2D, 'w_T', w_T, 'w_EB', w_EB, ...
               'f_2D', f_2D, 'f_T', f_T, 'f_EB', f_EB, 'EI', EI, 'zn', zn);
end


function f1 = timoshenko_1D(EI, kGA, rhoA, rhoI, L, ne)
% Premiere frequence d'une poutre de Timoshenko encastree-libre :
% elements a 2 noeuds (w, theta), cisaillement sous-integre, masse coherente
% avec inertie de rotation.
    le = L/ne;  n = 2*(ne+1);
    K = zeros(n);  M = zeros(n);
    Kb = EI/le*[0 0 0 0; 0 1 0 -1; 0 0 0 0; 0 -1 0 1];
    Bs = [-1/le, -1/2, 1/le, -1/2];
    Ks = kGA*le*(Bs'*Bs);
    Ml = le/6*[2 1; 1 2];
    Me = zeros(4);
    Me([1 3],[1 3]) = rhoA*Ml;
    Me([2 4],[2 4]) = rhoI*Ml;
    for e = 1:ne
        q = 2*(e-1) + (1:4);
        K(q,q) = K(q,q) + Kb + Ks;
        M(q,q) = M(q,q) + Me;
    end
    libre = 3:n;                                 % encastrement en x = 0
    lam = sort(real(eig(K(libre,libre), M(libre,libre))));
    f1 = sqrt(lam(1))/(2*pi);
end
