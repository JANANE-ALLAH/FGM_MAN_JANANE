# FGM-MAN — Dynamique non linéaire des poutres FGM par la Méthode Asymptotique Numérique

Code MATLAB de référence du mémoire de Master de **Mohamed JANANE ALLAH** :
> *Étude vibratoire linéaire et non linéaire des poutres en matériaux à gradient fonctionnel FGM*
> Université Hassan II de Casablanca, FSBM — LIMAT — 2017.

Le solveur implémente, dans le cadre de l'**élasticité plane 2D**, la résolution de la dynamique non linéaire géométrique d'une poutre encastrée-libre en matériau à gradient fonctionnel (P-FGM), via :

- discrétisation spatiale par **éléments finis Q8 sérendip** ;
- intégration temporelle implicite de **Newmark** (α=1/4, β=1/2) ;
- linéarisation par la **Méthode Asymptotique Numérique (MAN)** : transformation homotopique + développement en séries de Taylor d'ordre P + technique de continuation.

> Le Chapitre 3 du mémoire est la source théorique de référence. Voir [docs/THEORY_CODE_MAPPING.md](docs/THEORY_CODE_MAPPING.md) pour la correspondance équation par équation.

---

## Démarrage rapide

**Prérequis** : MATLAB R2014b ou supérieur (aucune toolbox additionnelle requise).

```matlab
% Depuis MATLAB, placez-vous dans le dossier du projet
cd 'C:\...\FGM_MAN_JANANE'
PRO_FGM
```

Le script produit :
- une figure « Résidus (MAN) » : log10 du résidu de l'équation à chaque pas ;
- une figure « Déplacement suivant x : U(t) » à l'extrémité libre ;
- une figure « Déplacement suivant z : W(t) » à l'extrémité libre.

---

## Cas-test par défaut

| Paramètre | Valeur |
|---|---|
| Géométrie | $L_x = 10$ m, $L_z = 1$ m, poutre encastrée en $x=0$ |
| Maillage | nx = 47, nz = 5 → 46 éléments Q8 |
| Matériau | P-FGM Acier (haut, $z>0$) / Zircon (bas, $z<0$) |
| Exposant N | 2 |
| Force | $F_z(t) = -10^7 \sin(15t)$ N à l'extrémité libre |
| Pas de temps | $\Delta t = 2 \times 10^{-4}$ s |
| Durée | $T_{max} = 2$ s |
| Ordre MAN | P = 11 |
| Tolérance | $\varepsilon = 10^{-6}$ |

Pour reproduire les autres cas-tests du Chapitre 3 (poutre isotrope Zircon, poutre Acier, influence de l'exposant N, etc.), voir [docs/USER_GUIDE.md § 3](docs/USER_GUIDE.md).

---

## Validation linéaire contre la théorie des poutres

`validation_poutre.m` compare le modèle 2D Q8 (mêmes routines que `PRO_FGM.m` : `Maillage`, `COMPOR`, `Matrice`, `force`, `CoLimte`) à la théorie des poutres, pour une poutre encastrée-libre ($L_x = 10$ m, $L_z = 1$ m, largeur 1 m, maillage 47 × 5 nœuds, 46 éléments) :

- **flèche statique** en bout sous $P = -10^6$ N, comparée à la formule de Timoshenko $w = \dfrac{PL^3}{3EI} + \dfrac{PL}{\kappa GA}$ ;
- **première fréquence propre**, comparée à un modèle 1D de Timoshenko à 400 éléments.

Les rigidités de référence ($EI$ autour du plan neutre, $\kappa GA$, $\rho A$, $\rho I$) sont **calculées dans le script par intégration du profil de matériau sur l'épaisseur**, indépendamment de `COMPOR.m`.

```matlab
validation_poutre                 % acier
validation_poutre('FGM', 2)       % P-FGM, exposant N = 2
validation_poutre('BICOUCHE')     % acier au-dessus, zircon en dessous
```

Résultat (code corrigé) :

| Poutre | $EI$ (N·m²) | Flèche Q8 (mm) | Timoshenko (mm) | Écart | $f_1$ Q8 (Hz) | $f_1$ Timoshenko (Hz) | Écart |
|---|---|---|---|---|---|---|---|
| Acier (`MET`) | 1,7500e10 | −19,136 | −19,193 | −0,30 % | 8,307 | 8,290 | +0,20 % |
| Zircon (`CRM`) | 1,2500e10 | −26,791 | −26,871 | −0,30 % | 11,357 | 11,334 | +0,20 % |
| P-FGM, $N=2$ | 1,4353e10 | −23,336 | −23,404 | −0,29 % | 9,809 | 9,789 | +0,20 % |
| P-FGM, $N=5$ | 1,3849e10 | −24,194 | −24,261 | −0,28 % | 10,603 | 10,584 | +0,19 % |
| P-FGM, $N=7$ | 1,3654e10 | −24,543 | −24,607 | −0,26 % | 10,819 | 10,799 | +0,18 % |
| Bi-couche | 1,4687e10 | −22,798 | −22,865 | −0,29 % | 9,157 | 9,139 | +0,20 % |

Avant la correction, la même validation donnait : acier −19,2 % sur la flèche (poids de Gauss) ; P-FGM et bi-couche −99,8 % (rigidité multipliée par 414) et $f_1 = 148$ Hz au lieu de 9,8 Hz pour le P-FGM ; le « bi-couche » était en fait entièrement en acier.

Deux autres contrôles ont été faits sur le code corrigé :

- **cohérence des routines** (P-FGM $N=2$, maillage 25 × 5) : pour un petit déplacement, `residuVec` et `sec_membre` retrouvent $K\,U$ à $7 \times 10^{-9}$ près, et la masse totale correspond à l'intégrale exacte de $\rho(z)$ ;
- **solveur MAN complet** : pour une charge faible ($F_z = -10^4$ N), la flèche en bout calculée par MAN (ordre $P=23$) coïncide avec une intégration de Newmark linéaire construite avec les mêmes $K$ et $M$, à $2 \times 10^{-8}$ près (résidu de l'ordre de $10^{-15}$).

La flèche augmente avec l'exposant $N$ (moins d'acier, donc moins rigide), et la poutre bi-couche est plus rigide que le P-FGM $N=2$.

---

## Corrections du 7 décembre 2026

Deux erreurs de l'implémentation d'origine sont corrigées (détail dans [docs/THEORY_CODE_MAPPING.md § 6](docs/THEORY_CODE_MAPPING.md)) :

1. **`GAUSS.m`** : les poids des milieux de côtés et du centre étaient permutés (somme 4,89 au lieu de 4), ce qui majorait $K$ et $M$ de 22 %.
2. **`COMPOR.m`** (`'FGM'`) : la matrice de comportement était additionnée sur tous les points de Gauss puis utilisée comme une seule matrice constante (rigidité multipliée par 414, aucun gradient selon $z$) ; la fraction volumique était évaluée hors de $[0,1]$ et $\rho$ écrasée. `COMPOR` renvoie maintenant $D$ et $\rho$ **par point de Gauss** (lus avec `DPG.m` et `RPG.m`).

Les charges par défaut des cas P-FGM et bi-couche passent de $-10^9$ N (mémoire) à $-10^7$ N, la valeur du mémoire ayant été ajustée à la rigidité erronée.

---

## Structure du projet

```
FGM_MAN_JANANE/
├── PRO_FGM.m              Script principal (driver MAN + Newmark)
├── Maillage.m             Générateur de maillage Q8
├── COMPOR.m               Loi de comportement (MET / CRM / FGM / BICOUCHE)
├── DPG.m, RPG.m           Lecture de D et rho au point de Gauss
├── Matrice.m              Assemblage matriciel global
├── Matric_elm.m           Matrices Ke, Me élémentaires
├── FForme.m, FUNCTION.m   Fonctions de forme Q8 sérendip
├── AO.m                   Matrice A(θ) de la déformation non linéaire
├── GAUSS.m                Points et poids de Gauss 3×3
├── MAT_GLOB.m, DDL_ELE.m  Routines d'assemblage
├── CoLimte.m              Conditions aux limites (encastrement)
├── force.m                Application du chargement
├── intial.m               Coefficients Newmark + initialisations
├── sec_membre.m, SMELLO.m Second membre dynamique
├── Fnlp.m, Spnl.m         Termes non-linéaires d'ordre P (MAN)
├── residuVec.m            Vérification du résidu de l'équation
├── run_chapter3.m         Cas-tests du Chapitre 3 (run_chapter3({'acier'}) pour un seul)
├── validation_poutre.m    Validation linéaire contre la théorie des poutres
├── docs/                  Documentation détaillée
└── document.pdf           Mémoire de référence (Chapitre 3)
```

Voir [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) pour le graphe d'appel complet.

---

## Documentation

| Document | Public visé |
|---|---|
| [docs/USER_GUIDE.md](docs/USER_GUIDE.md) | Utilisateur — comment lancer, paramétrer, interpréter les résultats |
| [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md) | Développeur — conventions, dette technique, contributions |
| [docs/THEORY_CODE_MAPPING.md](docs/THEORY_CODE_MAPPING.md) | Correspondance équation par équation Ch. 3 ↔ code |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) | Architecture scientifique et numérique du solveur |

---

## Limitations connues

1. Les paramètres physiques sont codés en dur dans le driver et dans `COMPOR.m`.
2. Le jacobien Q8 est supposé constant rectangulaire (`detJ = a*b/4`).
3. `ORDER_1.m`, `OrdreP.m`, `SM_FPNL.m` et `fe_elm.m` (code historique non appelé par les drivers) attendent encore une matrice `D` constante.
4. Les résultats des cas FGM et bi-couche du mémoire (Fig. 3.8 à 3.13) ne sont plus ceux de l'implémentation d'origine : voir « Corrections du 7 décembre 2026 » ci-dessous.

Voir [docs/DEVELOPER_GUIDE.md § 5](docs/DEVELOPER_GUIDE.md) pour la liste complète et les correctifs proposés.

---

## Référence

Si vous utilisez ce code, citez :

```
@mastersthesis{jananeallah2017fgm,
  author  = {JANANE ALLAH, Mohamed},
  title   = {Étude vibratoire linéaire et non linéaire des poutres en matériaux
             à gradient fonctionnel FGM},
  school  = {Université Hassan II de Casablanca, FSBM, LIMAT},
  year    = {2017},
  type    = {Mémoire de Master}
}
```

## Licence

Licence MIT : voir [LICENSE](LICENSE). Si vous utilisez ce code, citez le mémoire (référence ci-dessus).
