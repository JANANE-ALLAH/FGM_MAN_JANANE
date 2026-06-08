# Architecture scientifique et numérique

Ce document décrit l'**architecture du solveur** : choix scientifiques fondamentaux, décomposition logicielle, flux de données entre modules, et complexité algorithmique.

---

## 1. Vue d'ensemble scientifique

### 1.1 Le problème résolu

On résout le problème dynamique non linéaire d'une **poutre encastrée-libre** soumise à une force ponctuelle sinusoïdale à son extrémité libre, dans le cadre de l'**élasticité plane 2D** :

$$
[M]\{\ddot u(t)\} + [K(u)]\{u(t)\} = \lambda(t)\{F\}, \quad u(0) = 0,\ \dot u(0) = 0
$$

avec :
- $M$ : matrice de masse cohérente
- $K(u)$ : matrice de rigidité **tangente** (dépend de $u$ via la non-linéarité géométrique de Green-Lagrange)
- $\lambda(t) = \sin(\omega t)$ : modulation temporelle
- $F$ : amplitude spatiale de la force

### 1.2 Stratégie globale de résolution

```
┌──────────────────────────────────────────────────────────────────┐
│ Boucle temporelle (Newmark implicite, α=1/4, β=1/2)              │
│ pour chaque pas t = n·Δt :                                       │
│   ┌──────────────────────────────────────────────────────────┐   │
│   │ Sous-problème non linéaire : trouver Δu tel que          │   │
│   │   F^nl(Δu) + K_T(u^n)·Δu = SM(u^n, u̇^n, ü^n, F^n+1)      │   │
│   │                                                          │   │
│   │ Résolu par MAN :                                         │   │
│   │   1. Homotopie : passage à K* (pré-conditionneur)        │   │
│   │   2. Série Taylor d'ordre P en a (paramètre artificiel)  │   │
│   │   3. Continuation : tant que a_max ≥ 1 on accepte le pas │   │
│   └──────────────────────────────────────────────────────────┘   │
│   → Mise à jour u^{n+1}, u̇^{n+1}, ü^{n+1}                        │
│   → Calcul du résidu (qualité)                                   │
└──────────────────────────────────────────────────────────────────┘
```

### 1.3 Pourquoi la MAN ?

La Méthode Asymptotique Numérique (Cochelin et al., voir [`cochelin1994.pdf`](../../Journal%20of%20Sound%20and%20Vibration%20-%20Resonnance/Manuscript%202026_%20journal%20of%20sound/cochelin1994.pdf) référencé dans le manuscrit voisin) présente trois avantages clés pour ce type de problème :

1. **Linéarisation analytique exacte** : chaque ordre p est un problème linéaire avec la **même** matrice tangente $[K^*]$, donc **une seule factorisation** par changement de pré-conditionneur ;
2. **Auto-régulation du pas** : le rayon de convergence $a_{max}$ donne un critère d'arrêt naturel (vs. Newton-Raphson qui nécessite des heuristiques) ;
3. **Robustesse** : pas de problème de divergence dans les zones quasi-singulières (instabilités, snap-through).

---

## 2. Décomposition logicielle

### 2.1 Couches fonctionnelles

```
┌────────────────────────────────────────────────────────────────┐
│ COUCHE 0 — Pilote                                              │
│   PRO_FGM.m  (driver, boucle temporelle, contrôle continuation)│
└────────────────────────────────────────────────────────────────┘
           │
           ▼
┌────────────────────────────────────────────────────────────────┐
│ COUCHE 1 — Modèle physique                                     │
│   COMPOR.m   (loi de comportement matériau)                    │
│   force.m    (chargement)                                      │
│   CoLimte.m  (conditions aux limites)                          │
└────────────────────────────────────────────────────────────────┘
           │
           ▼
┌────────────────────────────────────────────────────────────────┐
│ COUCHE 2 — Discrétisation                                      │
│   Maillage.m  (génération nœuds/connectivités Q8)              │
│   FForme.m    (fonctions de forme + dérivées sur élément)      │
│   FUNCTION.m  (variante 2-ddl, utilisée par COMPOR)            │
│   GAUSS.m     (intégration 3×3)                                │
│   AO.m        (matrice A(θ) de la non-linéarité)               │
└────────────────────────────────────────────────────────────────┘
           │
           ▼
┌────────────────────────────────────────────────────────────────┐
│ COUCHE 3 — Algèbre linéaire élémentaire                        │
│   Matric_elm.m  (Ke, Me par intégration de Gauss)              │
│   SMELLO.m      (second membre élémentaire)                    │
│   Spnl.m        (terme non-linéaire MAN au pt de Gauss)        │
└────────────────────────────────────────────────────────────────┘
           │
           ▼
┌────────────────────────────────────────────────────────────────┐
│ COUCHE 4 — Assemblage                                          │
│   DDL_ELE.m   (mapping DDL locaux → globaux)                   │
│   MAT_GLOB.m  (assemblage matrice globale)                     │
│   Matrice.m   (boucle d'assemblage K, M)                       │
│   sec_membre.m (boucle d'assemblage SM)                        │
│   Fnlp.m      (boucle d'assemblage F^nl_p)                     │
└────────────────────────────────────────────────────────────────┘
           │
           ▼
┌────────────────────────────────────────────────────────────────┐
│ COUCHE 5 — Vérification                                        │
│   residuVec.m  (calcul du résidu pour contrôle qualité)        │
│   intial.m     (initialisations Newmark, vsig/vteta)           │
└────────────────────────────────────────────────────────────────┘
```

### 2.2 Flux de données (un pas de temps)

```
                       ┌──────────────┐
                  ┌────│ Un, Vn, An   │ (état au pas n)
                  │    └──────────────┘
                  ▼
            ┌──────────┐     ┌──────────┐
            │ Matrice  │────▶│  KT, Mg  │
            └──────────┘     └────┬─────┘
                                  ▼
        ┌────────────┐       ┌──────────────┐
        │ sec_membre │──────▶│      SM      │
        └────────────┘       └──────┬───────┘
                                    ▼
                              ┌──────────────┐
                              │ dU(:,1) =    │
                              │  K* \ SM     │
                              └──────┬───────┘
                                     ▼
                  ┌─────────────────────────────────┐
                  │ POUR p = 2 ... P+1 :             │
                  │   Fp = Fnlp(p, Un, dU, ...)      │
                  │   dU(:,p) = K* \ ((K*-KT)*dU(:,p-1) - Fp) │
                  └─────────────────┬───────────────┘
                                    ▼
                              ┌──────────────┐
                              │ amax via Fp+1│
                              └──────┬───────┘
                                     ▼
                       amax ≥ 1 ?
                          / \
                    OUI  /   \ NON
                        /     \
                       ▼       ▼
            ┌──────────────┐  ┌─────────────────────┐
            │ U = Un + ΣdU │  │ KN ← KT             │
            │ V, A mis à j.│  │ invKN ← inv(KN)     │
            │ Un ← U  etc  │  │ retour à l'étape SM │
            └──────┬───────┘  └─────────────────────┘
                   ▼
            ┌──────────────┐
            │ residuVec    │ → log10(NRES) stocké
            └──────────────┘
```

---

## 3. Structures de données principales

### 3.1 Connectivité du maillage

- `COOR(nnoeud, 2)` : coordonnées $(x, z)$ de chaque nœud.
- `CONN(nelt, 8)` : connectivité Q8 sérendip (ordre des nœuds : 4 coins + 4 milieux).

Élément Q8 sérendip (référence) :
```
       s
       ▲
   7───6───5
   │       │
   8       4   ──▶ r
   │       │
   1───2───3
```

### 3.2 Variables d'état dynamique

- `Un (ndlt × 1)` : déplacements au pas n
- `Vn (ndlt × 1)` : vitesses
- `An (ndlt × 1)` : accélérations
- `Sol_U (Npas × ndlt)` : historique complet
- `temps (1 × Npas)` : axe temporel

avec `ndlt = nnoeud × 2`.

### 3.3 Variables MAN

- `dU (ndlt × P)` : incréments par ordre, $\Delta u_p$ pour $p = 1..P$
- `vsig (nsig × P-1)` : contributions $\{S\}_p$ par point de Gauss
- `vteta (nteta × P-1)` : contributions $\{\theta\}_p$ par point de Gauss
- `Fpnl (ndlt × P+1)` : forces non-linéaires par ordre
- `nsig = 9 × 3 × nelt`, `nteta = 9 × 4 × nelt`

### 3.4 Variables de contrôle

- `amax` : rayon de convergence courant
- `a_max(ipas)` : historique
- `Sol_RES(ipas) = log10(NRES)` : historique du résidu

---

## 4. Complexité algorithmique

Pour un maillage de $N_{nd}$ nœuds, $N_{el}$ éléments Q8 (9 pts de Gauss) :

| Opération | Complexité | Fréquence |
|---|---|---|
| Assemblage $K$, $M$ | $O(N_{el} \cdot 9 \cdot 16^2)$ | 1× par pas de temps |
| Inversion $K^*$ | $O((2N_{nd})^3)$ | 1× par changement de pré-cond. |
| Backsolve $K^* \backslash b$ | $O((2N_{nd})^2)$ | $(P+1) \times$ par pas |
| Boucle MAN ordre p | $O(p \cdot N_{el} \cdot 9 \cdot 16)$ | $(P+1) \times$ par pas |

**Complexité totale par pas de temps** (sans changement de pré-cond.) :
$$ T_{pas} = O\!\left(N_{el} \cdot P^2 \cdot 144\right) + O\!\left(P \cdot N_{nd}^2 \cdot 4\right) $$

Avec $N_{el} = 46$, $P = 11$, $N_{nd} \approx 235$ → $T_{pas} \approx 10^6$ flops ≪ 1 ms.

**Coût dominant** : `inv(KN)` lorsque le pré-conditionneur change. À $N_{nd} = 235$, $\text{inv}$ ≈ $10^9$ flops → ~1 s par changement.

---

## 5. Hypothèses et limitations physiques

| Hypothèse | Impact | Validité |
|---|---|---|
| Élasticité 2D contraintes planes | Modèle 1D épaisseur réduite à comportement plan | Valide pour $h \ll L_z$, mais $L_z = h = 1$ ici → modèle pleinement 2D |
| Petites déformations / grands déplacements | Green-Lagrange linéarisé sur $\varepsilon$ | Valide tant que $\varepsilon < 10\%$ |
| Loi de mélange linéaire (P-FGM) | Mélange micro homogénéisé | Valide pour gradients lents devant la microstructure |
| Élément Q8 rectangulaire | Maillage régulier uniquement | Limite forte — voir [DEVELOPER_GUIDE § 5.5](DEVELOPER_GUIDE.md) |
| Aucun amortissement | Réponse purement conservative | Limitation majeure — voir extension TSDT_Damping du dépôt voisin |
| Force ponctuelle Dirac | Concentration de contraintes | Acceptable pour analyse globale |

---

## 6. Choix numériques discutables

1. **`inv(KN)` au lieu de `decomposition`** : MATLAB recommande `decomposition` depuis R2017b pour éviter la matérialisation explicite de l'inverse. Gain attendu : ×3 sur les backsolves, et meilleure stabilité numérique.

2. **Matrices `zeros` au lieu de `sparse`** : pour $N_{nd}$ modeste cela tient, mais limite la scalabilité. Avec $N_{nd} > 5000$, la version creuse devient indispensable.

3. **Pas de stratégie de pas de temps adaptatif** : seul `dt` fixe est supporté. Une stratégie adaptative basée sur `amax` (si on l'autorise à modifier `dt` au lieu de $K^*$) serait scientifiquement intéressante.

4. **Pas de calcul du nombre de changements de pré-conditionneur (`Npas_MAN`)** : la variable est incrémentée ([`PRO_FGM.m:136`](../PRO_FGM.m)) mais jamais reportée. Indicateur utile pour évaluer le coût total.

---

## 7. Extensions naturelles

### 7.1 Vers le manuscrit `Journal of Sound and Vibration`

Le dépôt voisin `Manuscript 2026_ journal of sound/TSDT_Damping/` étend ce solveur dans deux directions :
- **Théorie des poutres TSDT** (Third-order Shear Deformation Theory, Reddy) au lieu de l'élasticité 2D
- **Amortissement de Kelvin-Voigt** ajouté à l'équation dynamique

Les fichiers `TRANss4k.m`, `FORC_GLOB4k.m`, `DDL_ELE4K.m` y reprennent et étendent l'architecture présente. Ce dépôt **FGM_MAN_JANANE** reste la **référence canonique** du mémoire 2017.

### 7.2 Pistes ouvertes
- Support de l'amortissement de Rayleigh ($C = \alpha M + \beta K$)
- Couplage thermo-mécanique pour les FGM thermiques
- Extension 3D (élément hexaédrique HEX27)
- Analyse modale dans l'espace tangent ($K_T$ courant)
- Continuation en amplitude de chargement (pour études de bifurcation)

---

## 8. Références théoriques

| Référence | Disponibilité | Pertinence |
|---|---|---|
| Cochelin (1994), *A path-following technique via an asymptotic-numerical method* | `cochelin1994.pdf` (dépôt voisin) | Article fondateur de la MAN |
| Boutmir (2004), *Algorithmes implicites d'ordre supérieur pour la dynamique non linéaire des structures* | Référence [9] du mémoire | Méthodologie centrale |
| Dhatt & Touzot (2012), *Finite Element Method* | Référence [6] du mémoire | Manuel EF de référence |
| Bourihane et al. (2016), *Dynamic analysis of a thin-walled beam ...* | Référence [3] du mémoire | Application directe de la même méthode |
