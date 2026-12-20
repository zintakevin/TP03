// TP 03 - Methodes Numeriques 2 (S4 - 2026-2027) - Institut 2iE
// Groupe : ZONOU Zinta-Kevin, KONTILIGSONKO Abdoulaye, TIONOU Bibata
// Execution : exec("TP_03_Differences_finies_depart.sce", -1);
clear; clc; close();
sortie = pwd() + filesep() + "resultats_TP03" + filesep();
if isdir(sortie) == %f then mkdir(sortie); end
if exists("GRAPHIQUES") == 0 then GRAPHIQUES = %t; end

function [x, U, rho] = poisson1d(N, f, alpha, beta)
    if size(N,"*")<>1 | isreal(N)==%f | N<3 | N<>floor(N) | isnan(N) | isinf(N) then
        error("N doit etre un entier fini >= 3");
    end
    if size(alpha,"*")<>1 | isreal(alpha)==%f | isnan(alpha) | isinf(alpha) then
        error("alpha doit etre un reel fini");
    end
    if size(beta,"*")<>1 | isreal(beta)==%f | isnan(beta) | isinf(beta) then
        error("beta doit etre un reel fini");
    end
    h = 1 / N;
    x = (0:N)' * h;
    n = N - 1;
    A = diag(2*ones(n,1)) - diag(ones(n-1,1), 1) - diag(ones(n-1,1), -1);
    fx = f(x(2:N));
    if or(size(fx)<>[n 1]) | isreal(fx)==%f | or(isnan(fx)) | or(isinf(fx)) then
        error("f doit renvoyer un vecteur colonne reel fini de taille N-1");
    end
    b = (h^2) * fx;
    b(1) = b(1) + alpha;
    b($) = b($) + beta;
    Uint = A \ b;
    U = [alpha; Uint; beta];
    rho = norm(A * Uint - b, %inf);
endfunction

function [x, U, r, histoire, dt] = chaleurFTCS(N, T, rcible, epsilon)
    if size(N,"*")<>1 | isreal(N)==%f | N<3 | N<>floor(N) | isnan(N) | isinf(N) then
        error("N doit etre un entier >= 3");
    end
    if size(T,"*")<>1 | isreal(T)==%f | T<=0 | isnan(T) | isinf(T) then
        error("T doit etre fini et strictement positif");
    end
    if size(rcible,"*")<>1 | isreal(rcible)==%f | rcible<=0 | isnan(rcible) | isinf(rcible) then
        error("rcible doit etre fini et strictement positif");
    end
    if size(epsilon,"*")<>1 | isreal(epsilon)==%f | isnan(epsilon) | isinf(epsilon) then
        error("epsilon doit etre un scalaire fini");
    end
    h = 1 / N;
    x = (0:N)' * h;
    m = ceil(T / (rcible * h^2));
    dt = T / m;
    r = dt / (h^2);
    U = sin(%pi * x) + epsilon * sin((N - 1) * %pi * x);
    U(1) = 0; U($) = 0;
    histoire = zeros(m + 1, 2);
    histoire(1, :) = [0, norm(U, %inf)];
    for j = 1:m
        Unouveau = U;
        Unouveau(2:N) = U(2:N) + r * (U(1:N-1) - 2*U(2:N) + U(3:N+1));
        Unouveau(1) = 0; Unouveau($) = 0;
        U = Unouveau;
        histoire(j + 1, :) = [j * dt, norm(U, %inf)];
    end
endfunction

function [x, U, nu, H, dt, W] = ondes1d(N, T, nucible, g)
    if size(N,"*")<>1 | isreal(N)==%f | isnan(N) | isinf(N) | N<3 | N<>floor(N) then
        error("N entier fini >= 3 requis");
    end
    if size(T,"*")<>1 | isreal(T)==%f | isnan(T) | isinf(T) | T<=0 then
        error("T reel fini positif requis");
    end
    if size(nucible,"*")<>1 | isreal(nucible)==%f | isnan(nucible) | isinf(nucible) | nucible<=0 then
        error("Courant cible reel fini positif requis");
    end
    h = 1 / N;
    x = (0:N)' * h;
    m = ceil(T / (nucible * h));
    dt = T / m;
    nu = dt / h;
    U0 = g(x);
    if or(size(U0)<>[N+1, 1]) | isreal(U0)==%f | or(isnan(U0)) | or(isinf(U0)) then
        error("g doit renvoyer N+1 valeurs reelles finies en colonne");
    end
    if max(abs(U0([1, $]))) > 1d-12 then
        error("g doit respecter les deux bords nuls");
    end
    U0(1) = 0; U0($) = 0;
    W = zeros(N + 1, m + 1); W(:, 1) = U0;
    H = zeros(m + 1, 2); H(1, :) = [0, norm(U0, %inf)];
    U = U0;
    U(2:N) = U0(2:N) + 0.5 * (nu^2) * (U0(1:N-1) - 2*U0(2:N) + U0(3:N+1));
    W(:, 2) = U; H(2, :) = [dt, norm(U, %inf)];
    ancien = U0;
    for j = 2:m
        suivant = 2*U - ancien;
        suivant(2:N) = suivant(2:N) + (nu^2) * (U(1:N-1) - 2*U(2:N) + U(3:N+1));
        suivant(1) = 0; suivant($) = 0;
        ancien = U; U = suivant;
        W(:, j + 1) = U; H(j + 1, :) = [j * dt, norm(U, %inf)];
    end
endfunction

deff("y=zero(x)", "y = zeros(x)");
deff("y=deux(x)", "y = 2*ones(x)");
deff("y=sinus(x)", "y = %pi^2 * sin(%pi*x)");
deff("y=f_transfert(x)", "y = 4*%pi^2 * sin(2*%pi*x)");

for N = [4 10 20]
    [x, U, tmp_rho] = poisson1d(N, zero, 1, 3);
    assert_checktrue(norm(U - (1 + 2*x), %inf) < 1d-10);
    [x, U, tmp_rho] = poisson1d(N, deux, 0, 1);
    assert_checktrue(norm(U - (2*x - x.^2), %inf) < 1d-10);
end

[x20, U_tr, rho_tr] = poisson1d(20, f_transfert, 1, 3);
err_tr = norm(U_tr - (1 + 2*x20 + sin(2*%pi*x20)), %inf);
mprintf("Q2 Transfert (N=20) : E_inf = %.4e, rho_inf = %.4e\n", err_tr, rho_tr);

Ns = [20 40 80];
tab_poisson = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, rho] = poisson1d(N, sinus, 0, 0);
    er = U - sin(%pi * x);
    tab_poisson(j, 1:4) = [N, 1/N, norm(er, %inf), sqrt(sum(er(2:N).^2) / N)];
    tab_poisson(j, 6) = rho;
end
tab_poisson(1:2, 5) = log(tab_poisson(1:2, 3) ./ tab_poisson(2:3, 3)) / log(2);
tab_poisson(3, 5) = %nan;
csvWrite(tab_poisson, sortie + "poisson_convergence.csv");

x = (0:20)' / 20;
profils_chal = [x, sin(%pi * x)];
for T = [0.025 0.05 0.1]
    [x, U, r, H, dt] = chaleurFTCS(20, T, 0.4, 0);
    profils_chal = [profils_chal, U];
end
u_exact_chal = exp(-%pi^2 * 0.1) * sin(%pi * x);
profils_chal = [profils_chal, u_exact_chal];
csvWrite(profils_chal, sortie + "chaleur_profils.csv");

[xs, Us, rs, Hs, dts] = chaleurFTCS(20, 0.1, 0.4, 1d-6);
[xi, Ui, ri, Hi, dti] = chaleurFTCS(20, 0.1, 0.6, 1d-6);
csvWrite(Hs, sortie + "FTCS_stable.csv");
csvWrite(Hi, sortie + "FTCS_instable.csv");

deff("y=mode1(x)", "y = sin(%pi*x)");
deff("y=pulse05(x)", "y = max(1 - ((x - 0.5)/0.12).^2, 0).^3");
deff("y=pulse04(x)", "y = max(1 - ((x - 0.4)/0.12).^2, 0).^3");
deff("y=modeperturbe(x)", "y = sin(%pi*x) + 1d-6*sin(39*%pi*x)");

tab_ondes = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, nu, H, dt, W] = ondes1d(N, 0.4, 0.8, mode1);
    er = norm(U - cos(%pi * 0.4) * sin(%pi * x), %inf);
    tab_ondes(j, 1:5) = [N, 1/N, dt, nu, er];
end
tab_ondes(1:2, 6) = log(tab_ondes(1:2, 5) ./ tab_ondes(2:3, 5)) / log(2);
tab_ondes(3, 6) = %nan;
csvWrite(tab_ondes, sortie + "ondes_convergence.csv");

prof_mode = [(0:80)'/80, mode1((0:80)'/80)];
for T = [0.25 0.5 0.75]
    [xm, Um, tmp1, tmp2, tmp3, tmp4] = ondes1d(80, T, 0.8, mode1);
    prof_mode = [prof_mode, Um];
end
csvWrite(prof_mode, sortie + "ondes_mode.csv");

xo = (0:200)' / 200;
prof_p05 = [xo, pulse05(xo)];
for T = [0.05 0.1 0.15 0.2]
    [tmp1, U05, tmp2, tmp3, tmp4, tmp5] = ondes1d(200, T, 0.8, pulse05);
    prof_p05 = [prof_p05, U05];
end
csvWrite(prof_p05, sortie + "ondes_impulsion_05.csv");

[tmp1, U04_28, tmp2, tmp3, tmp4, tmp5] = ondes1d(200, 0.28, 0.8, pulse04);
exact04_28 = 0.5 * (pulse04(xo - 0.28) + pulse04(xo + 0.28));
csvWrite([xo, pulse04(xo), U04_28, exact04_28], sortie + "ondes_impulsion_04_transfert.csv");

[tmp1, tmp2, ns, Hs_o, tmp3, tmp4] = ondes1d(40, 1.0, 0.8, modeperturbe);
[tmp1, tmp2, ni, Hi_o, tmp3, tmp4] = ondes1d(40, 1.0, 1.1, modeperturbe);
csvWrite(Hs_o, sortie + "ondes_stable.csv");
csvWrite(Hi_o, sortie + "ondes_instable.csv");

if GRAPHIQUES then
    scf(1); clf();
    plot2d("ll", tab_poisson(:,2), [tab_poisson(:,3), tab_poisson(1,3)*(tab_poisson(:,2)/tab_poisson(1,2)).^2], [2, 5]);
    xtitle("Fig 1 - Poisson : Convergence spatiale (log-log)", "Pas h", "Erreur maximale E_inf");
    legend("Erreur E_inf", "Pente 2 de reference", 2); xgrid();
    xs2png(1, sortie + "fig1_poisson_convergence.png");

    scf(2); clf();
    plot2d("nl", Hs(:,1), Hs(:,2), 2);
    plot2d("nl", Hi(:,1), Hi(:,2), 5);
    xtitle("Fig 2 - Diffusion FTCS : Stabilite vs Instabilite", "Temps t", "Norme maximale ||U^n||_inf (log)");
    legend("Stable (r_cible = 0.4)", "Instable (r_cible = 0.6)", 2); xgrid();
    xs2png(2, sortie + "fig2_ftcs_stabilite.png");

    scf(3); clf();
    plot(profils_chal(:,1), profils_chal(:,2:5));
    plot(profils_chal(:,1), profils_chal(:,6), "k--");
    xtitle("Fig 3 - Diffusion FTCS : Evolution temporelle (N=20, r=0.4)", "Position x", "Temperature u(x,t)");
    legend("t=0", "t=0.025", "t=0.05", "t=0.1 (FTCS)", "t=0.1 (Exacte)", 1); xgrid();
    xs2png(3, sortie + "fig3_ftcs_profils.png");

    scf(4); clf();
    subplot(1,2,1);
    plot2d("ll", tab_ondes(:,2), [tab_ondes(:,5), tab_ondes(1,5)*(tab_ondes(:,2)/tab_ondes(1,2)).^2], [2, 5]);
    xtitle("Fig 4a - Ondes : Convergence", "Pas h", "Erreur E_inf");
    legend("E_inf", "Pente 2", 2); xgrid();
    subplot(1,2,2);
    plot(prof_mode(:,1), prof_mode(:,2:5));
    xtitle("Fig 4b - Ondes : Mode 1", "Position x", "Deplacement u");
    legend("t=0", "t=0.25", "t=0.5", "t=0.75", 1); xgrid();
    xs2png(4, sortie + "fig4_ondes_convergence_mode.png");

    scf(5); clf();
    subplot(1,2,1);
    plot(xo, prof_p05(:,2), "k-", xo, prof_p05(:,4), "b-", xo, prof_p05(:,6), "r-");
    plot(xo, 0.5*(pulse05(xo-0.2)+pulse05(xo+0.2)), "g--");
    xtitle("Fig 5a - Centre x0=0.5", "x", "u");
    legend("t=0", "t=0.1", "t=0.2 (Num)", "t=0.2 (d''Alembert)", 1); xgrid();
    subplot(1,2,2);
    plot(xo, pulse04(xo), "k-", xo, U04_28, "r-", xo, exact04_28, "g--");
    xtitle("Fig 5b - Transfert x0=0.4 (t=0.28)", "x", "u");
    legend("t=0", "t=0.28 (Num)", "t=0.28 (d''Alembert)", 1); xgrid();
    xs2png(5, sortie + "fig5_ondes_impulsion.png");

    scf(6); clf();
    plot2d("nl", Hs_o(:,1), Hs_o(:,2), 2);
    plot2d("nl", Hi_o(:,1), Hi_o(:,2), 5);
    xtitle("Fig 6 - Ondes : Condition CFL (nu=0.8 vs nu=1.1)", "Temps t", "Norme maximale ||U^n||_inf (log)");
    legend("Stable (nu = 0.8)", "Instable (nu ~ 1.081)", 2); xgrid();
    xs2png(6, sortie + "fig6_ondes_cfl.png");
end

disp("TAB POISSON (N, h, Einf, E2h, pN, rho_inf):"); disp(tab_poisson);
disp("TAB ONDES (N, h, dt, nu, Einf, pN):"); disp(tab_ondes);
mprintf("TP_03_EXECUTION_COMPLETE_OK\n");
