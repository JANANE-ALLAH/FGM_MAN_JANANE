function run_chapter3(case_names)
% RUN_CHAPTER3  Reproduit l'ensemble des cas-tests du Chapitre 3
%               du memoire de Mohamed JANANE ALLAH (Master 2017).
%
%   Lance 6 simulations couvrant les sections 3.5.1, 3.5.2 et 3.5.3,
%   et sauvegarde figures (.png) + solutions (.mat) dans le dossier results/.
%
%   Usage :
%       run_chapter3              % lance les 6 cas
%       run_chapter3({'acier'})   % un seul cas (ou une liste de cas)
%
%   Voir docs/USER_GUIDE.md pour la description detaillee des cas-tests.
%
%   Conformite : Chapitre 3, equations (3.22)-(3.34), Figures 3.4 a 3.13.

    results_dir = fullfile(pwd, 'results');
    if ~exist(results_dir, 'dir'); mkdir(results_dir); end

    if nargin < 1 || isempty(case_names)
        case_names = {'zircon','acier','fgm_n2','bicouche','fgm_n5','fgm_n7'};
    elseif ischar(case_names)
        case_names = {case_names};
    end
    t_total = tic;

    for k = 1:numel(case_names)
        cfg = make_case(case_names{k});
        fprintf('\n=== Cas %d/%d : %s (%s) ===\n', ...
            k, numel(case_names), cfg.name, cfg.section);
        t_case = tic;
        sim = simulate_case(cfg);
        save_case(sim, cfg, results_dir);
        fprintf('  Termine en %.1f s\n', toc(t_case));
    end

    fprintf('\nTous les cas ont ete reproduits en %.1f s.\n', toc(t_total));
    fprintf('Resultats dans : %s\n', results_dir);
end


function cfg = make_case(name)
% Definit la configuration d'un cas-test du Chapitre 3.

    cfg.name  = name;
    cfg.Lx    = 10;
    cfg.Lz    = 1;
    cfg.psi   = 1e-6;
    cfg.omega = 15;    % pulsation de la modulation lambda(t) = sin(omega*t)
    cfg.Fx    = 0;

    % Charge : -1e7 N pour tous les cas. Le memoire annonce -1e9 N pour les cas
    % FGM / bi-couche, valeur ajustee a la rigidite erronee de l'ancien COMPOR.m
    % (rigidite x414, voir docs/THEORY_CODE_MAPPING.md Sec. 6) ; avec la loi de
    % comportement corrigee -1e9 N donnerait des fleches de plusieurs metres.
    switch name
        case 'zircon'
            cfg.section = '3.5.1 Fig 3.4';
            cfg.TYPE = 'CRM';  cfg.N = 0;
            cfg.nx = 25;  cfg.nz = 5;
            cfg.Fz = -1e7;  cfg.dt = 2e-4;  cfg.Tmax = 2.0;  cfg.P = 11;

        case 'acier'
            cfg.section = '3.5.1 Fig 3.5';
            cfg.TYPE = 'MET';  cfg.N = 0;
            cfg.nx = 25;  cfg.nz = 5;
            cfg.Fz = -1e7;  cfg.dt = 2e-4;  cfg.Tmax = 2.0;  cfg.P = 11;

        case 'fgm_n2'
            cfg.section = '3.5.2 Fig 3.8/3.9 (P-FGM)';
            cfg.TYPE = 'FGM';  cfg.N = 2;
            cfg.nx = 25;  cfg.nz = 5;
            cfg.Fz = -1e7;  cfg.dt = 1e-4;  cfg.Tmax = 1.0;  cfg.P = 23;

        case 'bicouche'
            cfg.section = '3.5.2 Fig 3.8/3.9 (bi-couche)';
            cfg.TYPE = 'BICOUCHE';  cfg.N = 0;
            cfg.nx = 25;  cfg.nz = 5;
            cfg.Fz = -1e7;  cfg.dt = 1e-4;  cfg.Tmax = 1.0;  cfg.P = 23;

        case 'fgm_n5'
            cfg.section = '3.5.3 Fig 3.12/3.13 (N=5)';
            cfg.TYPE = 'FGM';  cfg.N = 5;
            cfg.nx = 25;  cfg.nz = 5;
            cfg.Fz = -1e7;  cfg.dt = 2e-4;  cfg.Tmax = 2.0;  cfg.P = 23;

        case 'fgm_n7'
            cfg.section = '3.5.3 Fig 3.12/3.13 (N=7)';
            cfg.TYPE = 'FGM';  cfg.N = 7;
            cfg.nx = 25;  cfg.nz = 5;
            cfg.Fz = -1e7;  cfg.dt = 2e-4;  cfg.Tmax = 2.0;  cfg.P = 23;

        otherwise
            error('run_chapter3:unknownCase', 'Cas inconnu : %s', name);
    end
end


function sim = simulate_case(cfg)
% Reprend la logique de PRO_FGM.m en version parametree.

    [COOR, CONN] = Maillage(cfg.nx, cfg.nz, cfg.Lx, cfg.Lz);
    nelt   = size(CONN, 1);
    nnoeud = size(COOR, 1);
    ndl    = 2;
    ndlt   = nnoeud * ndl;
    fix    = find(COOR(:,1) == 0);

    [D, rho] = COMPOR(COOR, CONN, cfg.Lz, cfg.N, cfg.TYPE);

    [bo, b1, b2, ao, a1, a2, fin, dU, Vn, Un, nsig, nteta] = ...
        intial(cfg.dt, nnoeud, ndl, cfg.P, nelt);

    [Kg, Mg] = Matrice(COOR, CONN, D, rho, Un);
    [F]      = force(cfg.Lx, COOR, cfg.Fx, cfg.Fz);
    KN       = ao*Mg + Kg;
    [KN, ~]  = CoLimte(KN, F, fix);
    [Kg, ~]  = CoLimte(Kg, F, fix);
    [Mg, ~]  = CoLimte(Mg, F, fix);
    An       = Mg \ (F - Kg*Un);
    invKN    = inv(KN); %#ok<MINV>  Conserve pour fidelite a PRO_FGM.m

    Npas = floor(cfg.Tmax/cfg.dt) + 1;
    Sol_U      = zeros(Npas, ndlt);
    Sol_RES    = zeros(Npas, 1);
    Sol_lambda = zeros(Npas, 1);
    a_max      = zeros(Npas, 1);
    temps      = zeros(1, Npas);
    V_hist     = zeros(ndlt, Npas);
    A_hist     = zeros(ndlt, Npas);

    t    = cfg.dt;
    ipas = 1;

    while (t < cfg.Tmax) && (ipas <= Npas)
        if fin == 0
            t = t + cfg.dt;
        end

        [Kg, Mg] = Matrice(COOR, CONN, D, rho, Un);
        KT = ao*Mg + Kg;

        lamda = sin(cfg.omega * t);
        Fg    = lamda * F;
        [SM]  = sec_membre(Fg, Un, Vn, An, D, rho, CONN, COOR, a1, a2);
        [KT, SM] = CoLimte(KT, SM, fix);

        % --- Ordre 1 MAN (eq. 3.32) ---
        dU(:,1) = invKN * SM;

        % --- Ordres p >= 2 MAN (eq. 3.33) ---
        vsig  = zeros(nsig,  cfg.P);
        vteta = zeros(nteta, cfg.P);
        Fpnl  = zeros(ndlt,  cfg.P+1);
        for I_ordre = 2 : cfg.P+1
            [Fp, vsig, vteta] = Fnlp(I_ordre, Un, dU, CONN, COOR, vsig, vteta, D);
            [~, Fp]           = CoLimte(KN, Fp, fix);
            Fpnl(:, I_ordre)  = -Fp;
            dU(:, I_ordre) = invKN * ((KN - KT)*dU(:, I_ordre-1) + Fpnl(:, I_ordre));
        end

        % --- Rayon de convergence (eq. 3.34) ---
        NJ = cfg.P + 1;
        XP = Fpnl(:, NJ)' * Fpnl(:, NJ);
        while XP == 0
            NJ = NJ - 1;
            if NJ < 2; break; end
            XP = Fpnl(:, NJ)' * Fpnl(:, NJ);
        end
        if NJ == 2
            amax = 0.9;
        else
            XP   = sqrt(XP);
            amax = (cfg.psi * (1/XP))^(1/(NJ+1));
        end

        % --- Continuation (eq. 3.4.5) ---
        if amax >= 1
            U = Un;
            for i = 1 : cfg.P
                U = U + dU(:, i);
            end
            Sol_U(ipas, :)   = U';
            A_hist(:, ipas)  = ao*(U - Un) - a1*Vn - a2*An;
            V_hist(:, ipas)  = bo*Vn + b1*An + b2*A_hist(:, ipas);
            Un = U;
            Vn = V_hist(:, ipas);
            An = A_hist(:, ipas);

            [RES]    = residuVec(CONN, COOR, D, rho, Un, An);
            RES      = RES - Fg;
            [~, RES] = CoLimte(KT, RES, fix);
            NRES     = norm(RES);
            if norm(Fg) >= 1
                NRES = NRES / (Fg' * Fg);
            end

            Sol_RES(ipas)    = log10(max(NRES, realmin));
            temps(ipas)      = t;
            Sol_lambda(ipas) = lamda;
            a_max(ipas)      = amax;
            fin              = 0;
            if mod(ipas, 100) == 0
                fprintf('  ipas=%5d  t=%.4f  amax=%.3e  log10(res)=%.2f\n', ...
                    ipas, t, amax, Sol_RES(ipas));
            end
            ipas = ipas + 1;

        elseif fin == 0
            fin    = 1;
            KN     = KT;
            invKN  = inv(KN); %#ok<MINV>
            fprintf('  [pre-conditionneur mis a jour, t=%.4f]\n', t);

        else
            warning('run_chapter3:infiniteLoop', ...
                'Boucle infinie a t=%.4f, arret du cas.', t);
            break;
        end
    end

    ipas_end = ipas - 1;

    sim.cfg        = cfg;
    sim.COOR       = COOR;
    sim.CONN       = CONN;
    sim.temps      = temps(1:ipas_end);
    sim.Sol_U      = Sol_U(1:ipas_end, :);
    sim.Sol_RES    = Sol_RES(1:ipas_end);
    sim.Sol_lambda = Sol_lambda(1:ipas_end);
    sim.a_max      = a_max(1:ipas_end);

    % Deplacements au bout libre (extremite x = Lx, z = 0 si dispo)
    i_tip = find(COOR(:,1) == cfg.Lx & COOR(:,2) == 0, 1, 'first');
    if isempty(i_tip)
        idx = find(COOR(:,1) == cfg.Lx);
        i_tip = idx(end);
    end
    sim.i_tip = i_tip;
    sim.U_tip = sim.Sol_U(:, 2*i_tip - 1);
    sim.W_tip = sim.Sol_U(:, 2*i_tip);
end


function save_case(sim, cfg, results_dir)
% Sauvegarde la solution (.mat) et un apercu graphique (.png).

    base = fullfile(results_dir, cfg.name);
    save([base '.mat'], 'sim', 'cfg', '-v7');

    f = figure('Visible', 'off', 'Position', [100 100 900 700]);

    subplot(3, 1, 1);
    plot(sim.temps, sim.U_tip, 'b', 'LineWidth', 1.2);
    grid on;
    title(sprintf('[%s] Deplacement U(t) au bout libre', cfg.section), ...
        'Interpreter', 'none');
    xlabel('temps (s)');
    ylabel('U (m)');

    subplot(3, 1, 2);
    plot(sim.temps, sim.W_tip, 'r', 'LineWidth', 1.2);
    grid on;
    title(sprintf('[%s] Deplacement W(t) au bout libre', cfg.section), ...
        'Interpreter', 'none');
    xlabel('temps (s)');
    ylabel('W (m)');

    subplot(3, 1, 3);
    plot(sim.temps, sim.Sol_RES, 'k', 'LineWidth', 1.0);
    grid on;
    title(sprintf('[%s] Residu MAN log10', cfg.section), ...
        'Interpreter', 'none');
    xlabel('temps (s)');
    ylabel('log10(|RES|)');

    print(f, [base '.png'], '-dpng', '-r150');
    close(f);
    fprintf('  Sauvegarde : %s.mat + %s.png\n', cfg.name, cfg.name);
end
