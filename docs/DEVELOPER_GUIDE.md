# Guide développeur — FGM-MAN

Ce guide est destiné aux personnes qui souhaitent **lire, modifier, étendre ou maintenir** le code. Il documente les conventions, la dette technique, et les correctifs prioritaires.

---

## 1. Conventions de nommage actuelles (à harmoniser)

Le code utilise un mélange de conventions :

| Élément | Style observé | Exemples |
|---|---|---|
| Fichiers principaux | CamelCase ou tout en majuscules | `Matrice.m`, `MAT_GLOB.m`, `FUNCTION.m` |
| Variables d'état | mixte | `Un`, `dU`, `KN`, `invKN`, `vsig`, `vteta` |
| Indices | `i`, `j`, `k`, `iel`, `ipg`, `I_ordre` | OK |
| Densité | `roh` (typo de `rho`) ou `rho` | incohérent |
| Acronymes | `SMELLO`, `SM`, `BR` | opaques |

**Convention recommandée** (à adopter en cas de refactoring) :
- Fonctions : `snake_case` (`mat_glob`, `compor`, `secmembre`)
- Variables physiques : symbole exact (`rho` jamais `roh`)
- Constantes : `UPPER_SNAKE_CASE`

---

## 2. Encodage des fichiers

Plusieurs fichiers contiennent des caractères mal décodés (`é → �`). Cause : encodage **Latin-1 / CP1252** ouvert avec un éditeur attendant de l'UTF-8.

**Conversion recommandée** (PowerShell) :

```powershell
Get-ChildItem *.m | ForEach-Object {
    $content = Get-Content $_.FullName -Encoding Default
    Set-Content -Path $_.FullName -Value $content -Encoding UTF8
}
```

À faire **après commit initial** pour préserver l'historique.

---

## 3. Graphe d'appel effectif

Seuls les fichiers de cette chaîne sont **réellement exécutés** par le driver :

```
PRO_FGM.m
├── Maillage.m
├── COMPOR.m ── FUNCTION.m, GAUSS.m
├── intial.m ── GAUSS.m
├── force.m
├── CoLimte.m
└── BOUCLE TEMPS :
    ├── Matrice.m ── Matric_elm.m ── FForme.m, AO.m, GAUSS.m, DPG.m, RPG.m
    │                                MAT_GLOB.m, DDL_ELE.m
    ├── sec_membre.m ── SMELLO.m ── FForme.m, AO.m, GAUSS.m, DPG.m, RPG.m
    ├── BOUCLE MAN :
    │   └── Fnlp.m ── Spnl.m, FForme.m, AO.m, GAUSS.m, DDL_ELE.m, DPG.m
    └── residuVec.m ── FForme.m, AO.m, GAUSS.m, DDL_ELE.m, DPG.m, RPG.m
```

### 3.1 Fichiers orphelins (code mort)

Les fichiers suivants implémentent une **version alternative** du calcul MAN basée sur un stockage 4D (`dTET(:,:,iel,:)`, `dSS(:,:,iel,:)`). Cette chaîne n'est **jamais appelée** :

- [`ORDER_1.m`](../ORDER_1.m) — ordre 1 alternatif
- [`OrdreP.m`](../OrdreP.m) — ordre P alternatif
- [`SM_FPNL.m`](../SM_FPNL.m) — assemblage de F^nl alternatif
- [`fe_elm.m`](../fe_elm.m) — matrice élémentaire alternative
- [`Deplacement.m`](../Deplacement.m) — utilitaire utilisé uniquement par les orphelins ci-dessus
- [`fnlintp.m`](../fnlintp.m) — **fichier vide (0 ligne)**

**Décision recommandée** : soit les supprimer (perte d'information), soit les déplacer dans un dossier `legacy/` avec un README expliquant le pourquoi de la duplication.

---

## 4. Représentation interne des champs

### 4.1 Indexation des DDL

Pour `ndl = 2` DDL/nœud (U, W) et nœud `n` :
- DDL U : indice global `2n - 1`
- DDL W : indice global `2n`

Cette convention est utilisée par [`DDL_ELE.m`](../DDL_ELE.m), [`CoLimte.m`](../CoLimte.m), [`force.m`](../force.m).

### 4.2 Stockage MAN (`vsig`, `vteta`)

Dans [`Fnlp.m`](../Fnlp.m) / [`Spnl.m`](../Spnl.m), les variables stockent les contributions par **point de Gauss** :

- `vteta` : taille `nteta × (P-1)` où `nteta = 9·4·nelt` (9 pts de Gauss × 4 composantes × nelt)
- `vsig` : taille `nsig × (P-1)` où `nsig = 9·3·nelt` (9 pts de Gauss × 3 composantes × nelt)

Index courants `IDIA_sig`, `IDIA_teta` sont incrémentés de 3 ou 4 à chaque point de Gauss visité, balayés dans l'ordre `iel × ipg`.

### 4.3 Convention de signe MAN

Le mémoire (3.33) :  $\Delta u_P = [K^*]^{-1} (([K^*]-[K_T])\Delta u_{P-1} - F^{nl}_{P-1})$

Le code [`PRO_FGM.m:74-77`](../PRO_FGM.m) :
```matlab
[Fp,vsig,vteta] = Fnlp(I_ordre,Un,dU,CONN,COOR,vsig,vteta,D);
Fpnl(:,I_ordre) = -Fp;    % NB : signe inversé ici
dU(:,I_ordre)   = invKN*((KN-KT)*dU(:,I_ordre-1) + Fpnl(:,I_ordre));
```

Conformité : ✓ (le `−Fp` correspond bien au `−F^{nl}_{P-1}` de l'équation).

---

## 5. Dette technique et correctifs prioritaires

### 5.1 ✅ Résolu — signature de `residuVec.m`

`residuVec(CONN, COOR, D, rho, Un, An)` a désormais la signature attendue par les drivers (`PRO_FGM.m`, `run_chapter3.m`) et lit `D` et `rho` par point de Gauss (`DPG`, `RPG`).

### 5.2 ✅ Résolu — cas bi-couche et loi de comportement graduée

Le cas `'BICOUCHE'` existe dans [`COMPOR.m`](../COMPOR.m) (acier au-dessus du plan moyen, zircon en dessous).

**Correction du 7 déc. 2026** (cas `'FGM'` et `'BICOUCHE'`). L'ancienne version **additionnait** `D` (et `rho` pour le bi-couche) sur tous les points de Gauss de tous les éléments, puis passait cette somme comme **une seule matrice constante** à toutes les routines d'intégration. Conséquences : rigidité multipliée par 414 (46 éléments × 9 points), aucune variation de $E$ selon $z$, fraction volumique $(z/h+\tfrac12)^N$ évaluée hors de $[0,1]$ (le maillage va de $z=0$ à $z=L_z$ alors que la loi suppose $|z|\le h/2$).

Désormais `COMPOR` renvoie les propriétés **par point de Gauss** :

| Matériau | `D` | `rho` |
|---|---|---|
| `'MET'`, `'CRM'` | 3×3 | scalaire |
| `'FGM'`, `'BICOUCHE'` | 3×3×9×nelt, `D(:,:,ig,iel)` | 9×nelt, `rho(ig,iel)` |

Les routines d'intégration lisent la valeur locale avec [`DPG.m`](../DPG.m) et [`RPG.m`](../RPG.m), qui acceptent les deux formes (un matériau homogène n'a donc rien à changer) :

| Routine | Modification |
|---|---|
| `Matrice.m` → `Matric_elm.m` | indice d'élément `iel` transmis ; `DPG`/`RPG` à chaque point de Gauss |
| `sec_membre.m` → `SMELLO.m` | idem |
| `Fnlp.m` → `Spnl.m` | `Fnlp` passe `DPG(D, iel, ii)` à `Spnl` (inchangé) |
| `residuVec.m` | `DPG`/`RPG` à chaque point de Gauss |

> Les routines historiques `ORDER_1.m`, `OrdreP.m`, `SM_FPNL.m` et `fe_elm.m` ne sont appelées par aucun driver ; elles attendent encore un `D` constant et n'ont pas été modifiées.

**Poids de Gauss** : `GAUSS.m` avait permuté les poids des milieux de côtés et du centre (somme 4,89 au lieu de 4). Corrigé le même jour.

Le script [`validation_poutre.m`](../validation_poutre.m) vérifie le résultat contre la théorie des poutres (voir le README).

### 5.3 🟠 Externaliser les paramètres physiques

Créer `parameters.m` :

```matlab
function p = parameters(case_name)
    switch case_name
        case 'Zircon_3_5_1'
            p.TYPE = 'CRM'; p.N = 0;
            p.nx = 47; p.nz = 5; p.Lx = 10; p.Lz = 1;
            p.Fz = -1e7; p.dt = 2e-4; p.Tmax = 2.0; p.P = 11;
        case 'FGM_3_5_3_N2'
            p.TYPE = 'FGM'; p.N = 2;
            p.nx = 25; p.nz = 5; p.Lx = 10; p.Lz = 1;
            p.Fz = -1e7; p.dt = 2e-4; p.Tmax = 2.0; p.P = 23;   % le mémoire annonce -1e9 (voir USER_GUIDE § 3.2)
        % ... etc
    end
    p.eps = 1e-6;
end
```

Puis dans `PRO_FGM.m` : `p = parameters('FGM_3_5_3_N2'); ...`.

### 5.4 🟡 Fichier vide

[`fnlintp.m`](../fnlintp.m) est vide (0 ligne). À supprimer.

### 5.5 🟡 Jacobien Q8 constant

[`FForme.m:46`](../FForme.m) : `detJ = a*b/4`. Cette formule n'est valide que pour un **élément Q8 rectangulaire à arêtes alignées avec les axes**. Pour supporter un maillage déformé, utiliser la version générique de [`fe_elm.m:12-15`](../fe_elm.m) :

```matlab
J = [NR(1, 1:2:end)*x, NR(1, 1:2:end)*z;
     NS(1, 1:2:end)*x, NS(1, 1:2:end)*z];
detJ = det(J);
invJ = inv(J);
DNx  = invJ(1,1)*NR + invJ(1,2)*NS;
DNz  = invJ(2,1)*NR + invJ(2,2)*NS;
G    = [DNx(1,:); DNz(1,:); DNx(2,:); DNz(2,:)];
```

### 5.6 🟡 Performances

- `inv(KN)` → préférer `decomposition(KN)` (R2017b+) ou factorisation LU explicite.
- Boucles d'assemblage 1×1 → vectoriser avec `accumarray` et `sparse`.
- `Kg = zeros(nnoeud*ndl)` → préférer `sparse(nnoeud*ndl, nnoeud*ndl)`.

### 5.7 🟢 `clear all` → `clear; clc; close all;`

[`PRO_FGM.m:5`](../PRO_FGM.m) : `clear all` invalide aussi les fonctions compilées. Utiliser `clear` seul.

---

## 6. Ajouter un nouveau cas-test

1. Ouvrir [`PRO_FGM.m`](../PRO_FGM.m).
2. Modifier les paramètres en en-tête (§ 2 du USER_GUIDE).
3. Sauvegarder sous un nouveau nom : `run_zircon.m`, `run_FGM_N5.m`, etc.
4. Pour chaque exécution, sauvegarder les résultats :
   ```matlab
   save(sprintf('results_%s.mat', case_id), 'temps', 'Sol_U', 'Sol_RES');
   ```

---

## 7. Comment contribuer (proposition de workflow Git)

```bash
# 1. Forker / cloner
git clone <repo>.git
cd FGM_MAN_JANANE

# 2. Créer une branche feature
git checkout -b fix/residuVec-signature

# 3. Coder, tester
# 4. Commit avec message descriptif
git commit -m "fix(residuVec): align signature with driver call (closes #N)"

# 5. Pousser et ouvrir PR
git push origin fix/residuVec-signature
```

Structure de branches suggérée :
- `main` — état stable, code vérifié
- `dev` — intégration des features avant release
- `feature/<nom>` — développement isolé
- `fix/<nom>` — correctifs
- `paper/<nom>` — branches dédiées à un article ou un manuscrit

---

## 8. Roadmap suggérée

| Priorité | Tâche | Effort estimé |
|---|---|---|
| P1 | Corriger `residuVec` (§ 5.1) | 30 min |
| P1 | Ajouter cas bi-couche (§ 5.2) | 1 h |
| P1 | Supprimer fichier vide et code mort (§ 5.4) | 15 min |
| P2 | Externaliser les paramètres (§ 5.3) | 2 h |
| P2 | Script `run_chapter3.m` reproduisant les 5 cas-tests | 2 h |
| P2 | Tests de non-régression (1 cas analytique simple) | 4 h |
| P3 | Refonte SPARSE des assemblages | 1 jour |
| P3 | Encodage UTF-8 systématique | 30 min |
| P4 | Portage Python (NumPy + SciPy.sparse) | 1 semaine |
| P4 | Validation croisée avec Abaqus (cf. conclusion mémoire) | variable |
