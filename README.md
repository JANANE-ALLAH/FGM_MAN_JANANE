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
| Force | $F_z(t) = -1{,}5 \times 10^8 \sin(15t)$ N à l'extrémité libre |
| Pas de temps | $\Delta t = 2 \times 10^{-4}$ s |
| Durée | $T_{max} = 2$ s |
| Ordre MAN | P = 11 |
| Tolérance | $\varepsilon = 10^{-6}$ |

Pour reproduire les autres cas-tests du Chapitre 3 (poutre isotrope Zircon, poutre Acier, influence de l'exposant N, etc.), voir [docs/USER_GUIDE.md § 3](docs/USER_GUIDE.md).

---

## Structure du projet

```
FGM_MAN_JANANE/
├── PRO_FGM.m              Script principal (driver MAN + Newmark)
├── Maillage.m             Générateur de maillage Q8
├── COMPOR.m               Loi de comportement (MET / CRM / FGM)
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

1. La signature de `residuVec.m` est incohérente avec l'appel du driver — un correctif est documenté dans [docs/DEVELOPER_GUIDE.md § 5.1](docs/DEVELOPER_GUIDE.md).
2. Le cas « composite bi-couche » (Fig 3.8/3.9 du mémoire) n'est pas implémenté dans `COMPOR.m`.
3. Les paramètres physiques sont codés en dur dans le driver et dans `COMPOR.m`.
4. Le jacobien Q8 est supposé constant rectangulaire (`detJ = a*b/4`).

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
