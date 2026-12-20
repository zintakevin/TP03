# TP 03 – Méthodes Numériques 2 (S4 – 2026–2027)
*Institut 2iE* | Enseignant : Dr Babacar LEYE

## 1. Membres du groupe et répartition des rôles
* *Membre 1 :* ZONOU Zinta-Kévin — Assemblage Poisson 1D, tests aux bords et transfert Q2.
* *Membre 2 :* KONTILIGSONKO Abdoulaye — Diffusion FTCS, étude de stabilité et contre-exemple Q8-Q9.
* *Membre 3 :* TIONOU Bibata — Module Ondes 1D, condition CFL, transfert Q13 et mise en forme GitHub/LaTeX.
(Rotation effectuée entre programmation, vérification mathématique et analyse physique).

## 2. Environnement et reproductibilité
* *Logiciel :* Scilab 2025.1.0 (compatible Scilab 6.1.1).
* *Commande d'exécution :*
  Placer Scilab dans le dossier du projet, puis exécuter :
  scilab
  GRAPHIQUES = %t;
  exec("TP_03_Differences_finies_depart.sce", -1);
  
* *Sorties générées automatiquement dans resultats_TP03/ :*
  * poisson_convergence.csv : Tableau $(N, h, E_\infty, E_{2,h}, p_N, \rho_\infty)$ pour $N \in \{20, 40, 80\}$.
  * chaleur_profils.csv & chaleur_convergence.csv : Profils temporels et convergence FTCS ($\epsilon=0, r_{\text{cible}}=0.4$).
  * FTCS_stable.csv & FTCS_instable.csv : Historiques de norme maximale ($r_{\text{cible}}=0.4$ vs $0.6$).
  * ondes_convergence.csv & ondes_mode.csv : Convergence et oscillation du mode propre ($N=80$).
  * ondes_impulsion_05.csv & ondes_impulsion_04_transfert.csv : Propagation et transfert (centre $x_0=0.4$, $T_{\max}=0.28$).
  * ondes_stable.csv & ondes_instable.csv : Diagnostic CFL ($\nu_{\text{cible}}=0.8$ vs $1.1$).
  * fig1_*.png à fig6_*.png : Les 6 figures légendées du rapport.

## 3. Déclaration des emprunts, adaptations et assistance IA
* *Code de référence :* Les signatures des fonctions (poisson1d, chaleurFTCS, ondes1d) et la structure des validations proviennent du squelette TP_03_Differences_finies_depart.sce et des scripts de référence du CM03 (CM03_fonctions_Scilab.sci).
* *Adaptations effectuées :*
  1. *Transfert Poisson (Q2) :* Implémentation du cas $u_\star(x) = 1 + 2x + \sin(2\pi x)$ avec second membre $f(x) = 4\pi^2\sin(2\pi x)$ et bords $\alpha=1, \beta=3$.
  2. *Transfert Ondes (Q13) :* Déplacement du centre de l'impulsion compacte de $0.5$ à $0.4$ (support $[0.28, 0.52]$) et limitation de la comparaison avec d'Alembert à $T_{\max} = 0.28$ (avant réflexion du front gauche en $x=0$).
  3. *Export automatisé :* Sauvegarde directe des tableaux CSV et des 6 figures PNG dans resultats_TP03/.
* *Utilisation d'IA et vérifications indépendantes :* Un assistant IA a été utilisé pour structurer le code Scilab et la mise en page LaTeX. Tous les résultats ont été vérifiés indépendamment à la main par le groupe :
  * Résolution exacte du système $3\times 3$ pour Poisson ($N=4$, vecteur $(7/16, 3/4, 15/16)^T$).
  * Calcul au centre après 1 pas pour FTCS ($N=4, r=0.4 \implies 0.7656854249$) et test de l'impulsion $(0,0,1,0,0)$ au pas 2 ($0.36$).
  * Calcul au centre après 1 pas pour les ondes ($N=4, T=0.2, \nu=0.8 \implies 0.81254834$).
  * Calcul analytique des facteurs d'amplification ($|G_{19}| > 1$ pour $r>0.5$ et $|\lambda_{\max}| \approx 2.22 > 1$ pour $\nu > 1$).