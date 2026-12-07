# Guide utilisateur — FGM-MAN

Ce guide explique comment exécuter le solveur, paramétrer un cas-test, et interpréter les résultats produits.

---

## 1. Installation et exécution

### 1.1 Prérequis

| Composant | Version | Notes |
|---|---|---|
| MATLAB | R2014b ou supérieur | Aucune toolbox additionnelle |
| OS | Windows / Linux / macOS | Indépendant |
| Mémoire RAM | ≥ 4 Go | Le maillage 46 él. génère des matrices ~500×500 |

### 1.2 Lancement

```matlab
cd '<chemin>/FGM_MAN_JANANE'
PRO_FGM
```

Durée d'exécution typique (cas par défaut, T=2 s, dt=2e-4) : **2 à 5 minutes** sur un poste standard.

Sorties affichées en console :
- numéro du pas de temps en cours `ipas`
- rayon de convergence `amax` à chaque pas

Sorties graphiques :
- Figure 1 : Résidu MAN en échelle logarithmique (qualité de la solution)
- Figure 2 : Déplacement axial $U(t)$ à l'extrémité libre
- Figure 3 : Déflexion transverse $W(t)$ à l'extrémité libre

---

## 2. Paramètres modifiables

Tous les paramètres sont concentrés dans l'en-tête de [`PRO_FGM.m`](../PRO_FGM.m) (lignes 7 à 26).

### 2.1 Géométrie et maillage

```matlab
nx = 47;   % nombre de nœuds suivant x (longueur)  — doit être impair pour Q8
nz =  5;   % nombre de nœuds suivant z (épaisseur) — doit être impair pour Q8
Lx = 10;   % longueur de la poutre (m)
Lz =  1;   % épaisseur de la poutre (m)
```

> Le nombre d'éléments Q8 est `((nx-1)*(nz-1))/4`. Avec nx=47, nz=5 : **46 éléments**.

### 2.2 Matériau

```matlab
TYPE_Materiau = 'FGM';   % 'CRM' (céramique) | 'MET' (métal) | 'FGM' (gradient) | 'BICOUCHE'
N_exposant    = 2;       % exposant de la loi de puissance V(z) = (z/h + 0.5)^N, z depuis le plan moyen
```

Les propriétés des matériaux constitutifs sont **codées en dur** dans [`COMPOR.m`](../COMPOR.m) :

| Matériau | E (Pa) | ν | ρ (kg/m³) |
|---|---|---|---|
| Métal (Acier) | 2{,}10 × 10¹¹ | 0{,}30 | 7850 |
| Céramique (Zircon) | 1{,}50 × 10¹¹ | 0{,}30 | 3000 |

Pour modifier, éditer [`COMPOR.m`](../COMPOR.m) : lignes 24-35 (MET, CRM) et ligne 51 (métal et céramique de FGM et BICOUCHE).

`COMPOR` renvoie, pour `'FGM'` et `'BICOUCHE'`, la loi de comportement et la masse volumique **à chaque point de Gauss** (la cote $z$ est mesurée depuis le plan moyen : métal sur la face supérieure, céramique sur la face inférieure) ; pour `'MET'` et `'CRM'`, une matrice 3×3 et un scalaire. Les routines d'intégration lisent la valeur locale avec `DPG.m` et `RPG.m`.

### 2.3 Chargement

```matlab
Fx = 0;          % force horizontale (N)
Fz = -1e7;       % force verticale  (N) — appliquée à l'extrémité libre
```

Le chargement est modulé temporellement par la fonction d'amplification `lamda = sin(15*t)` à la ligne 58 du driver.

### 2.4 Schéma temporel et MAN

```matlab
psi  = 1e-6;     % tolérance ε pour le rayon de convergence
dt   = 2e-4;     % pas de temps (s)
Tmax = 2.0;      % durée totale de simulation (s)
P    = 11;       % ordre de troncature des séries de Taylor MAN
```

Les coefficients de Newmark sont fixés dans [`intial.m`](../intial.m) :
`α = 1/4`, `β = 1/2` (schéma inconditionnellement stable).

---

## 3. Reproduction des cas-tests du Chapitre 3 du mémoire

### 3.1 § 3.5.1 — Poutre homogène isotrope (Zircon ou Acier)

| Cas | TYPE_Materiau | N_exposant | nx | nz | dt | Tmax | P | Fz |
|---|---|---|---|---|---|---|---|---|
| Zircon (Fig 3.4) | `'CRM'` | — | 47 | 5 | 2e-4 | 2.0 | 11 | -1e7 |
| Acier (Fig 3.5) | `'MET'` | — | 47 | 5 | 2e-4 | 2.0 | 11 | -1e7 |

### 3.2 § 3.5.2 — Comparaison P-FGM vs composite bi-couche

| Cas | TYPE_Materiau | N_exposant | nx | nz | dt | Tmax | P | Fz |
|---|---|---|---|---|---|---|---|---|
| P-FGM (Fig 3.8/3.9) | `'FGM'` | 2 | 25 | 5 | 1e-4 | 1.0 | 23 | -1e7 |
| Bi-couche (Fig 3.8/3.9) | `'BICOUCHE'` | — | 25 | 5 | 1e-4 | 1.0 | 23 | -1e7 |

> **Charge.** Le mémoire annonce $F_z = -10^9$ N pour ces cas. Cette valeur avait été ajustée à la rigidité erronée de l'ancien `COMPOR.m` (rigidité multipliée par 414, voir [THEORY_CODE_MAPPING.md § 6](THEORY_CODE_MAPPING.md)) ; avec la loi de comportement corrigée elle donne des flèches de plusieurs mètres. Les cas utilisent $-10^7$ N, comme les poutres isotropes. Pour retrouver $-10^9$ N, modifier `cfg.Fz` dans `run_chapter3.m`.

### 3.3 § 3.5.3 — Influence de l'exposant N

Lancer trois simulations indépendantes avec :

```matlab
TYPE_Materiau = 'FGM';
N_exposant    = 2;   % puis 5, puis 7
nx = 25; nz = 5;
Fz = -1e7;
dt = 2e-4; Tmax = 2.0;
P = 23;
```

Comparer les courbes $U(t)$ et $W(t)$ pour reproduire les Fig 3.12 et 3.13.

---

## 4. Interprétation des résultats

### 4.1 Résidu MAN

`Sol_RES(ipas) = log10(NRES)` mesure la qualité de la solution à chaque pas de temps.

| Valeur typique | Interprétation |
|---|---|
| ≤ −10 | Convergence excellente, série MAN couvre l'incrément |
| −10 à −6 | Convergence acceptable |
| ≥ −4 | Mauvaise convergence — réduire `dt`, augmenter `P` ou changer le pré-conditionneur |

### 4.2 Rayon de convergence `amax`

Si `amax ≥ 1` à chaque pas, la série de Taylor MAN couvre intégralement l'incrément $\Delta u$. Si `amax < 1`, le pré-conditionneur $[K^*]$ est remis à jour et la chaîne de continuation reprend depuis le même pas (voir § 3.4.5 du mémoire).

### 4.3 Sauvegarde des résultats

Le driver ne sauvegarde **pas automatiquement** les résultats. Pour exporter :

```matlab
save('resultats_FGM_N2.mat', 'temps', 'Sol_U', 'Sol_RES', 'a_max', 'Sol_lambda');
```

---

## 5. Dépannage

| Symptôme | Cause probable | Remède |
|---|---|---|
| `Not enough input arguments` dans `residuVec` | Bug de signature connu (cf. DEVELOPER_GUIDE § 5.1) | Appliquer le patch documenté |
| `amax` chronique < 1 | Pas de temps trop grand pour la dynamique | Diviser `dt` par 2 |
| Résidu qui diverge | Force trop intense → grandes déformations hors hypothèse | Réduire `Fz` ou raffiner le maillage |
| `Out of memory` | Maillage trop fin | Augmenter le pas du maillage ou utiliser des matrices creuses (cf. DEV § 6.4) |
| Caractères `�` dans les commentaires | Encodage Latin-1 / CP1252 | Ouvrir avec « File → Save As → UTF-8 » |

---

## 6. Sortie attendue (cas par défaut)

Après ~3 minutes, les figures doivent montrer :
- des oscillations $W(t)$ d'amplitude ~3 m (poutre élastiquement souple pour cette force) ;
- des oscillations $U(t)$ d'amplitude ~1 m (couplage non-linéaire via $A(\theta)$) ;
- un résidu logarithmique stable autour de −12.

Comparez visuellement à la Fig 3.4 du mémoire pour le cas Zircon (`TYPE_Materiau='CRM'`, Fz=-1e7).
