# TP2 — EDO — S4 — Groupe 16

## Groupe et contributions

| Membre | Badge | Identifiant GitHub | Contributions concrètes |
|---|---|---|---|
| KONDO Ibrahim | 20240844 | ibrahimakondo278 | Dépôt du travail sur GitHub |
| SINARE Amar Djalil | 20240853 | Pas de compte GitHub | Vérification des calculs |
| ZONGO Wendabnoma Ezékiel | 20240034 | Pas de compte GitHub | Test du code |

Le travail a été relu par tous les membres avant l'envoi.

## Objectif

Comparer Euler, Heun et RK4 puis choisir une méthode et un pas pour un modèle thermique.

## Dépôt

- Lien du dépôt : https://github.com/ibrahimakondo278/TP2-EDO-S4-G16
- Le rapport déposé sur Moodle donne le lien du commit final. Le ZIP remis correspond à ce commit.

## Environnement et relance

- Version Scilab utilisée : Scilab 2024.0.0.
- Placer les fichiers `.sci` et `.sce` dans le même dossier.
- Ouvrir ce dossier dans Scilab, puis lancer :

```scilab
exec("TP_02_Application_Etudiant.sce", -1);
```

- Aucun fichier ni dépendance ajouté.
- Sorties produites dans le même dossier : `TP2_methodes.csv`, `TP2_convergence.csv` et deux figures PNG.
  Les autres résultats (Q1, Q2, Q5 à Q10) s'affichent dans la console Scilab.

## Vérifications effectuées

- Q1 (un pas, `y'=-2y`, `h=0,1`) : Euler 0,8 ; Heun 0,82 ; RK4 0,818733. Coûts 1, 2 et 4.
- Q2 (`y'=1`, `N=10`) : les trois méthodes retrouvent `2+t` (écart < 1e-12), avec `t0=0`, `tN=1`,
  11 valeurs et des coûts de 10, 20 et 40.
- Test dépendant du temps (`y'=t`, un pas `h=0,2`) : 0 avec Euler, 0,02 avec Heun et RK4.
- NaN dans l'ordre : normal sur la dernière ligne de chaque méthode (pas de ligne suivante).
- À `N=5`, les trois calculs sont instables : l'ordre est noté non interprétable dans le CSV.

## Fichiers et résultats

| Fichier | Rôle |
|---|---|
| `TP_02_Outils_EDO.sci` | Solveur : Euler (fourni), Heun et RK4 (complétés) |
| `TP_02_Application_Etudiant.sce` | Contrôles, convergence, stabilité et application thermique |
| `TP2_methodes.csv` | Numéro de chaque méthode : 1 = euler, 2 = heun, 3 = rk4 |
| `TP2_convergence.csv` | Erreurs, ordres, stabilité et ordre interprétable (Q3) |
| `TP2_fig1_convergence.png` | Erreur en fonction de h (Q4) |
| `TP2_fig2_stabilite.png` | Trajectoires pour h = 0,2 et h = 0,1 (Q6) |
| `Rapport_TP02.tex` | Source LaTeX du rapport |

## Synthèse et limites

- Ordres observés : environ 1 (Euler), 2 (Heun) et 4 (RK4).
- Choix pour le modèle thermique : RK4 avec un pas de 100 s (erreur 0,071 °C, 40 évaluations).
- Limite : le modèle suppose une température uniforme et P, H, θa constants. Une erreur de 2 W/K
  sur H change la température de 1,7 à 2,5 °C.
- Détails dans le rapport de trois pages déposé sur Moodle.

## Sources et aides

- Sujet du TP2 et kit Scilab fourni.
- Code fourni dans le kit : solveur, méthode d'Euler, test constant, fonction `ordre_edo`.
- Nos ajouts : Heun, RK4, contrôles Q1/Q2, calculs Q3 à Q10, CSV et figures.
-Une IA a été utilisée pour rédiger le rapport LaTeX et pour nous aider à trouver et corriger une erreur dans notre code .
