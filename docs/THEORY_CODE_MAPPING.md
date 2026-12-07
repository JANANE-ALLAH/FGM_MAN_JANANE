# Correspondance théorie ↔ code — Chapitre 3 du mémoire

Ce document trace, **équation par équation**, la correspondance entre le Chapitre 3 du mémoire de Mohamed JANANE ALLAH et les fichiers MATLAB du dépôt. Chaque ligne du tableau ci-dessous est vérifiable par lecture directe du code.

> Le chapitre 3 traite la dynamique non linéaire des poutres FGM par la **Méthode Asymptotique Numérique (MAN)**.

---

## 1. § 3.2 — Cinématique et caractéristiques mécaniques

### 1.1 Propriétés du matériau (§ 3.2.1)

| Concept PDF | Équation | Code | Conformité |
|---|---|---|---|
| Loi de mélange P-FGM, module d'Young | $E(z)_F = (E_1 - E_2)\,V(z)_m + E_2$ | [`COMPOR.m:75`](../COMPOR.m) : `E = g*Em + (1-g)*Ec` | ✅ (avec $E_1 = E_m$, $E_2 = E_c$) |
| Loi de mélange P-FGM, Poisson | $\nu(z)_F = (\nu_1 - \nu_2)\,V(z)_m + \nu_2$ | [`COMPOR.m:76`](../COMPOR.m) : `V = g*Vm + (1-g)*Vc` | ✅ |
| Loi de mélange P-FGM, densité | $\rho(z)_F = (\rho_1 - \rho_2)\,V(z)_m + \rho_2$ | [`COMPOR.m:77`](../COMPOR.m) : `rho(in,i) = g*rohm + (1-g)*rohc` | ✅ |
| Fraction volumique | $V(z)_m = (z/h + 1/2)^N$ | [`COMPOR.m:70`](../COMPOR.m) : `g = (Zm/h + 0.5)^N_exposant`, où `Zm` est la cote du point de Gauss mesurée depuis le plan moyen (le maillage va de $z=0$ à $z=L_z$) | ✅ (corrigé le 7 déc. 2026, voir ci-dessous) |

### 1.2 Champ de déplacement (§ 3.2.2)

| Concept PDF | Équation | Code | Conformité |
|---|---|---|---|
| Champ 2D | $U(M) = \{U(x,z,t), W(x,z,t)\}$ | DDL 2/nœud, `ndl = 2` | ✅ |

### 1.3 Tenseur de Green-Lagrange (§ 3.2.3)

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.1) $\gamma_{ij} = \tfrac{1}{2}(\partial U_i/\partial x_j + \partial U_j/\partial x_i) + \tfrac{1}{2}\sum_k \partial U_k/\partial x_i \cdot \partial U_k/\partial x_j$ | partition linéaire/non-linéaire implémentée séparément | ✅ |
| (3.2) Forme vectorielle | $\{\gamma\} = \{\gamma_{xx}, \gamma_{zz}, 2\gamma_{xz}\}^T$ | ✅ |
| (3.3) $\{\gamma\} = [H]\{\theta\} + \tfrac{1}{2}[A(\theta)]\{\theta\}$ | [`Matric_elm.m:12-21`](../Matric_elm.m), [`AO.m`](../AO.m) | ✅ |
| (3.4) $\{\gamma\} = [H + \tfrac{1}{2}A(\theta)]\{\theta\}$ | utilisé pour $S = D(H + 0.5A)\theta$ ([`Matric_elm.m:17`](../Matric_elm.m)) | ✅ |
| (3.6) $\{\theta\} = \{U_{,x}, U_{,z}, W_{,x}, W_{,z}\}^T$ | `TETA = G*Ue` ; $G$ construit dans [`FForme.m:36-44`](../FForme.m) | ✅ |

Matrice $[H]$ ([`Matric_elm.m:12-14`](../Matric_elm.m)) :
```
H = [1 0 0 0;
     0 0 0 1;
     0 1 1 0];
```
→ correspond exactement à l'équation (3.3) du mémoire.

Matrice $[A(\theta)]$ ([`AO.m:3-5`](../AO.m)) :
```matlab
A = [TETA(1)   0         TETA(3)   0       ;
     0         TETA(2)   0         TETA(4) ;
     TETA(2)   TETA(1)   TETA(4)   TETA(3) ];
```
→ correspond exactement à l'équation (3.3) du mémoire (matrice 3×4).

### 1.4 Loi de comportement (§ 3.2.4)

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.8)–(3.9) $\{S\} = [C(z)]\{\gamma\}$, $[C(z)] = \tfrac{E(z)}{1-\nu(z)^2} \begin{bmatrix}1 & \nu & 0 \\ \nu & 1 & 0 \\ 0 & 0 & (1-\nu)/2\end{bmatrix}$ | [`COMPOR.m:78`](../COMPOR.m) : `D(:,:,in,i) = (E/(1-V^2))*[1 V 0; V 1 0; 0 0 (1-V)/2]` — évaluée à **chaque point de Gauss** et lue par `DPG.m` | ✅ (corrigé le 7 déc. 2026) |

---

## 2. § 3.3 — Principe de Hamilton

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.10) $\delta H = \delta \int_{t_0}^{t_1} (T - P) dt = 0$ | base théorique pour (3.17) | (théorique) |
| (3.11) $\delta T = \int \rho(z)\{\delta\dot{U}\}^T\{\dot{U}\} d\Omega$ | terme cinétique → matrice de masse $M$ | ✅ |
| (3.13) Intégration par parties → terme inertiel | → $M\ddot{u}$ | ✅ |
| (3.15) $\delta W_d = \int \{\delta\gamma\}^T \{S\} d\Omega$ | → forces internes ($K(u)u$) | ✅ |
| (3.16) $\delta W_{ext} = \lambda(t) \int \{\delta U\}^T \{F\} d\Omega$ | [`PRO_FGM.m:58-59`](../PRO_FGM.m) : `lamda = sin(15*t); Fg = lamda*F` | ✅ |
| (3.17) $\int (\rho\{\delta U\}^T\{\ddot U\} + \{\delta\gamma\}^T\{S\}) d\Omega = \lambda(t)\int\{\delta U\}^T\{F\}d\Omega$ | équilibre dynamique global | ✅ |

---

## 3. § 3.4 — Algorithme de résolution (MAN + Newmark)

### 3.1 Discrétisation EF (§ 3.4.1)

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.18) $U = \sum N_i u_i$ | [`FForme.m:15-16`](../FForme.m) (matrice N 2×16 pour Q8) | ✅ |
| Système éq. (3.18 bis) $\{U\} = [N]\{u^e\}$, $\{\theta\} = [G]\{u^e\}$ | [`FForme.m`](../FForme.m) : N et G assemblés | ✅ |
| (3.19) $\{S(\theta)\}^e = [C(z)]\{\gamma\}^e$ | [`Matric_elm.m:17`](../Matric_elm.m) : `S = D*(H+0.5*A)*TETA` | ✅ |
| (3.20) $\{\gamma\}^e = [B(u)]\{u^e\}$ avec $[B(u)] = [H + \tfrac{1}{2}A(\theta)][G]$ | [`Matric_elm.m:16`](../Matric_elm.m) : `B = (H+A)*G` ⚠ | ⚠ Voir note ci-dessous |
| (3.21) Équations de mouvement élémentaires assemblées | boucle élém. dans [`Matrice.m`](../Matrice.m) | ✅ |
| (3.22) $[M]\{\ddot u\} + [K]\{u\} = \lambda(t)\{F\}$ | `Kg`, `Mg` assemblées | ✅ |

> **Note technique sur (3.20)** : Le code utilise `B = (H + A)*G` (sans le facteur 1/2 devant A). Cette différence n'est **pas** une erreur : `B` ici est en fait $B = B^l + B^{nl}$ où $B^l = HG$ et $B^{nl} = AG$, et c'est la matrice de rigidité **tangente** qui est calculée comme $K_t = \int (B^T D B + G^T \hat{S} G) d\Omega$. Le facteur 1/2 apparaît bien dans le calcul du tenseur $S$ via (3.19) : `S = D*(H+0.5*A)*TETA` ([`Matric_elm.m:17`](../Matric_elm.m)). Conforme à la formulation tangente standard.

### 3.2 Discrétisation temporelle Newmark (§ 3.4.2)

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.23) $[M]\{\ddot u\}^{n+1} + [K]\{u\}^{n+1} = \lambda^{n+1}\{F\}$ | implicite, formé à chaque pas | ✅ |
| (3.24) Relations $u^{n+1}, \dot u^{n+1}, \ddot u^{n+1}$ | [`PRO_FGM.m:109-114`](../PRO_FGM.m) : `A(:,ipas)=a0*(U-Un)-a1*Vn-a2*An` ; idem V | ✅ |
| Coefficients $a_0 = 1/(\Delta t^2 \alpha)$, $a_1 = 1/(\Delta t\, \alpha)$, $a_2 = 1/(2\alpha) - 1$ | [`intial.m:5-9`](../intial.m) | ✅ |
| Coefficients $b_0 = 1$, $b_1 = \Delta t(1-\beta)$, $b_2 = \Delta t \beta$ | [`intial.m:7-8`](../intial.m) | ✅ |
| (3.25) Système Newmark dynamique | `KN = a0*Mg + Kg` ([`PRO_FGM.m:33`](../PRO_FGM.m)) | ✅ |

> Paramètres fixés à `α = 1/4`, `β = 1/2` ([`intial.m:2-3`](../intial.m)) — schéma inconditionnellement stable (cf. (3.24)).

### 3.3 Transformation par homotopie (§ 3.4.3)

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.26) Changement de variable $\Delta u = u^{n+1} - u^n$ | inconnue effective `dU` | ✅ |
| (3.27) Définition de $\{SM\}$ et $\{F^{nl}(\Delta u, \Delta u)\}$ | `SM` calculé par [`sec_membre.m`](../sec_membre.m), `Fp` par [`Fnlp.m`](../Fnlp.m) | ✅ |
| (3.28) $\{F^{nl}\} + [K_T]\{\Delta u\} = \{SM\}$ | équation tangente | ✅ |
| (3.29) $[K^*]\{\Delta u\} + a\{F^{nl}\} + a([K_T]-[K^*])\{\Delta u\} = a\{SM\}$ | implémenté ordre par ordre via (3.32)/(3.33) | ✅ |

> Pré-conditionneur $[K^*]$ = `KN` initial, inversé une fois ([`PRO_FGM.m:39`](../PRO_FGM.m)), mis à jour quand $a_{max} < 1$ ([`PRO_FGM.m:134-135`](../PRO_FGM.m)).

### 3.4 Développement en séries de Taylor (§ 3.4.4)

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.30) $\{\Delta u(a)\} = a\{\Delta u\}_1 + a^2 \{\Delta u\}_2 + \cdots + a^P \{\Delta u\}_P$ | `dU(:,1)`, `dU(:,2)`, ..., `dU(:,P)` | ✅ |
| (3.32) **Ordre 1** : $\{\Delta u\}_1 = [K^*]^{-1} \{SM\}$ | [`PRO_FGM.m:65`](../PRO_FGM.m) : `dU(:,1) = invKN*SM` | ✅ |
| (3.33) **Ordre p ≥ 2** : $\{\Delta u\}_P = [K^*]^{-1} (([K^*] - [K_T])\{\Delta u\}_{P-1} - \{F^{nl}_{P-1}\})$ | [`PRO_FGM.m:73-78`](../PRO_FGM.m) ; `Fpnl(:,I_ordre) = -Fp` puis `dU(:,I_ordre) = invKN*((KN-KT)*dU(:,I_ordre-1) + Fpnl(:,I_ordre))` | ✅ |

> Le calcul de $F^{nl}_p$ procède par **convolution des séries** sur la non-linéarité $A(\theta)$. Voir [`Spnl.m:24-54`](../Spnl.m) : boucle `for ir = 1:Iordre-1` qui somme $D \cdot 0.5 B_r V_{pr}$ et $B_r^T \sigma_{pr}$.

### 3.5 Technique de continuation (§ 3.4.5)

| Équation PDF | Code | Conformité |
|---|---|---|
| (3.34) $a_{max} = (\varepsilon / \|F^{nl}_{P+1}\|)^{1/(P+1)}$ | [`PRO_FGM.m:82-94`](../PRO_FGM.m) | ✅ |
| Test $a_{max} \geq 1$ → valider pas, sinon changer $[K^*]$ | [`PRO_FGM.m:102-136`](../PRO_FGM.m) | ✅ |

> Le code ajoute un **garde-fou** : si $F^{nl}_{P+1} = 0$ (donc $XP = 0$), on remonte d'un ordre (`NJ = NJ - 1`) jusqu'à trouver une contribution non-nulle ([`PRO_FGM.m:84-87`](../PRO_FGM.m)). Subtilité utile en pratique.

---

## 4. Résumé des conformités

| Section PDF | Couverture code | Conformité globale |
|---|---|---|
| § 3.2.1 P-FGM | Complète | ✅ |
| § 3.2.1 E-FGM (exponentielle) | **Non implémentée** | ❌ |
| § 3.2.2 Cinématique 2D | Complète | ✅ |
| § 3.2.3 Green-Lagrange | Complète | ✅ |
| § 3.2.4 Loi $[C(z)]$ | Complète | ✅ |
| § 3.3 Principe de Hamilton | Complète | ✅ |
| § 3.4.1 Discrétisation EF Q8 | Complète | ✅ |
| § 3.4.2 Newmark | Complète | ✅ |
| § 3.4.3 Homotopie | Complète | ✅ |
| § 3.4.4 Séries Taylor MAN | Complète | ✅ |
| § 3.4.5 Continuation | Complète | ✅ |
| § 3.5.1 Cas isotropes | Reproductible (Zircon, Acier) | ✅ |
| § 3.5.2 Composite bi-couche | Cas `'BICOUCHE'` de `COMPOR.m` (acier au-dessus du plan moyen, zircon en dessous) | ✅ |
| § 3.5.3 Influence N (P-FGM) | Reproductible | ✅ |

---

## 5. Différences notables entre le PDF et le code

1. **Loi E-FGM** (mémoire § 2.4.5, Tableau 2.6) annoncée mais **non implémentée** dans `COMPOR.m`.
2. **Paramètres physiques codés en dur** : matériaux uniquement Acier (210 GPa, 7850 kg/m³) et Zircon (150 GPa, 3000 kg/m³). Le mémoire mentionne aussi Aluminium et Alumine pour les cas linéaires du Ch. 2.
3. **Maillage** : code utilise 46 éléments par défaut ; mémoire annonce 94 (cas 3.5.1) ou 24 (cas 3.5.2). Voir [DEVELOPER_GUIDE.md § 5](DEVELOPER_GUIDE.md).

Ces écarts sont **typiques d'un code de recherche** où les paramètres sont ajustés à la main par cas-test. Une refactorisation centralisant les paramètres (cf. DEV § 5.3) suffit à les résoudre.

---

## 6. Corrections du 7 décembre 2026 (`GAUSS.m`, `COMPOR.m`)

Deux erreurs de l'implémentation d'origine faussaient les résultats ; elles sont corrigées et la validation linéaire (voir le [README](../README.md#validation-linéaire-contre-la-théorie-des-poutres)) confirme l'accord avec la théorie des poutres.

1. **Poids de Gauss** (`GAUSS.m`) : les poids des milieux de côtés ($\tfrac{5}{9}\cdot\tfrac{8}{9}$) et du centre ($\tfrac{8}{9}\cdot\tfrac{8}{9}$) étaient permutés ; leur somme valait $4{,}89$ au lieu de $4$, d'où des matrices $K$ et $M$ trop grandes de 22 %.
2. **Loi de comportement graduée** (`COMPOR.m`, cas `'FGM'` et `'BICOUCHE'`) :
   - $[C]$ était **additionnée** sur tous les points de Gauss de tous les éléments, puis utilisée comme **une seule matrice constante** : rigidité multipliée par le nombre de points de Gauss (414 pour 46 éléments) et aucune variation de $E$ selon $z$ ;
   - la fraction volumique $(z/h+\tfrac12)^N$, établie pour $z\in[-h/2,h/2]$, était appliquée à des cotes de $0$ à $L_z$ (valeurs hors de $[0,1]$), et $ho$ était écrasée à chaque point (valeur du dernier point seulement) ;
   - `COMPOR` renvoie maintenant $[C]$ et $ho$ **par point de Gauss** (`D` : 3×3×9×nelt, `rho` : 9×nelt), avec la cote mesurée depuis le plan moyen ; `Matric_elm`, `SMELLO`, `Fnlp` et `residuVec` les lisent via `DPG.m` et `RPG.m`. Les cas `'MET'` et `'CRM'` gardent une matrice 3×3 et un scalaire.

Conséquence : les résultats des cas P-FGM et bi-couche du mémoire (Fig. 3.8 à 3.13) ne sont plus ceux de l'implémentation d'origine ; les charges `Fz = -1e9` de ces cas avaient été ajustées à la rigidité erronée.
