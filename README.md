# Projet Quantitative Risk Management (QRM) — Modélisation par Copules

**Master 2 Actuariat — ISFA — Université Lyon 1** (Cours de Mme Maud Thomas)

## 1. Sujet & Motivation Actuarielle (Risque Catastrophe / Solvabilité II)
**Modélisation de la dépendance des crues concomitantes du Rhône et de la Saône à la Confluence de Lyon.**

En assurance Non-Vie (régime français **CatNat** et module **Risque Catastrophe du SCR Solvabilité II**), l'exposition aux inondations de l'agglomération lyonnaise (secteur Confluence / Gerland — campus de l'ISFA) dépend simultanément de deux grands cours d'eau qui se rejoignent à Lyon :
- $X_1 = Q_{\text{Rhône}}$ ($\text{m}^3/\text{s}$) : débit en amont sur le Haut-Rhône (**régime nivo-glaciaire alpin**, soutenu en été par la fonte nivale/glaciaire et la régulation du Léman).
- $X_2 = Q_{\text{Saône}}$ ($\text{m}^3/\text{s}$) : débit en amont sur la Saône (**régime pluvial océanique**, caractérisé par un étiage marqué en été et de fortes crues hivernales).

Par conservation de la masse hydraulique, le débit total sollicitant les digues à l'aval immédiat de la Confluence est :
$$L = Q_{\text{Lyon}} = X_1 + X_2.$$

**Pourquoi les copules sont-elles indispensables ici ?**
1. **Marginales hétérogènes et non gaussiennes** : $X_1$ suit une loi **Log-Normale** tandis que $X_2$ suit une loi de **Weibull** (rejet net de la normalité univariée et bivariée du Chapitre 2). Seul le **théorème de Sklar** permet de coupler deux lois marginales de familles distinctes.
2. **Asymétrie radiale ($C \neq C^*$) et dépendance de queue supérieure ($\lambda_U > 0, \lambda_L = 0$)** :
   - En basses eaux (été), la fonte alpine soutient le Rhône alors que la Saône est à l'étiage $\implies$ **quasi-indépendance dans la queue inférieure ($\lambda_L \approx 0$)**.
   - Lors des perturbations synoptiques majeures balayant l'Est de la France, les deux bassins reçoivent simultanément des précipitations intenses $\implies$ **crues concomitantes dans la queue supérieure ($\lambda_U > 0$)**.
   - Comme souligné dans le cours (Chapitre 3, Diapo 59 sur le $\chi$-plot), *« un $\tau$ de Kendall modéré ($\hat{\tau} = 0{,}184$) peut cacher une dépendance faible au centre et forte dans les queues »*.

---

## 2. Source officielle du jeu de données
- **Producteur / Plateforme** : **Hub'Eau / HydroPortail (Eaufrance — Ministère de la Transition Écologique)**, données publiques ouvertes sous *Licence Ouverte Etalab 2.0* (`https://hubeau.eaufrance.fr/page/api-hydrometrie`).
- **Stations hydrométriques officielles** :
  - `V163002001` : *Le Rhône à Lagnieu (CNR)* — débits moyens journaliers validés (`QmnJ`).
  - `U430001001` : *La Saône à Mâcon [amont] (DREAL)* — débits moyens journaliers validés (`QmnJ`).
- **Période & Échantillonnage i.i.d.** : Sur la période commune **1987–2025** ($13\,881$ jours), extraction par *declustering hydrologique* des pics locaux du débit confluent sur fenêtres glissantes de $\pm 25$ jours (garantissant l'indépendance météorologique entre épisodes successifs), soit **$n = 225$ épisodes indépendants**.

---

## 3. Structure du dépôt (prêt à déposer sur Moodle)
```text
QRM_projet/
├── projet_copules_QRM.R               # Script R principal commenté (à déposer sur Moodle)
├── data/
│   ├── crues_confluence_lyon.csv      # Jeu de données (n = 225 épisodes, à déposer sur Moodle)
│   └── telecharger_donnees_hubeau.R   # Script annexe reproductible d'extraction API Hub'Eau
├── figures/                           # 6 graphiques HD (300 DPI) prêts à insérer dans les slides
│   ├── 01_marginales_rhone_saone.png
│   ├── 02_diagnostic_gaussianite_chap2.png
│   ├── 03_pseudo_observations_asymetrie.png
│   ├── 04_chi_plot_et_K_plot.png
│   ├── 05_courbes_de_niveau_copules.png
│   └── 06_mesures_risque_VaR_ES_SolvabiliteII.png
└── results/                           # Tableaux récapitulatifs exportés en CSV
    ├── 01_statistiques_descriptives.csv
    ├── 02_ajustement_marginales.csv
    ├── 03_comparaison_et_validation_copules.csv
    └── 04_mesures_de_risque_QRM.csv
```

### Exécution du script R
Depuis un terminal (environnement Conda `r_qrm` déjà configuré) ou dans RStudio :
```bash
conda activate r_qrm
Rscript projet_copules_QRM.R
```

---

## 4. Résumé des principaux résultats numériques

1. **Rejet du modèle Gaussien multivarié (Chapitre 2)** :
   - Shapiro-Wilk : $p = 9{,}37 \times 10^{-8}$ ($X_1$) et $p = 5{,}61 \times 10^{-6}$ ($X_2$).
   - Distance de Mahalanobis bivariée vs $\chi^2(2)$ : test KS $p = 0{,}0219 < 0{,}05$ $\implies$ rejet.
2. **Ajustement des lois marginales** :
   - $X_1$ (Rhône) : **Log-Normale** ($\hat{\mu}_1 = 6{,}6824$, $\hat{\sigma}_1 = 0{,}4040$, KS $p = 0{,}543$).
   - $X_2$ (Saône) : **Weibull** ($\hat{k}_2 = 1{,}6574$, $\hat{\lambda}_2 = 896{,}05$, KS $p = 0{,}443$).
3. **Sélection & Validation des copules (Chapitre 3)** :
   - Tests d'indépendance ($\tau$ de Kendall, $\rho_S$ de Spearman, et test non-paramétrique $S_n^\Pi$) : $p \le 0{,}0015 \implies$ rejet net de $H_0 : C = \Pi$.
   - Le test de qualité d'ajustement de **Cramér–von Mises ($S_n^{\text{GOF}}$)** au seuil de $5\%$ **rejette** la copule de Clayton ($p = 0{,}001$), la copule de Frank ($p = 0{,}005$) et **la copule Gaussienne ($p = 0{,}017$)** !
   - Seules les deux copules capturant la **dépendance de queue supérieure ($\lambda_U > 0, \lambda_L = 0$)** sont **validées** par Cramér–von Mises et minimisent l'AIC/BIC :
     1. **Copule de Survie de Clayton ($C_\theta^{\text{Cl}*}$)** : $\hat{\theta}_{\text{MPL}} = 0{,}4608$ ($\hat{\lambda}_U = 0{,}222$), $\text{AIC} = -23{,}40$, $\text{CvM } p = 0{,}147$.
     2. **Copule de Gumbel ($C_\theta^{\text{Gu}}$)** : $\hat{\theta}_{\text{MPL}} = 1{,}2314$ ($\hat{\lambda}_U = 0{,}244$), $\text{AIC} = -22{,}35$, $\text{CvM } p = 0{,}121$.
   - Cohérence remarquable des 4 méthodes d'estimation du cours (MM-Kendall, MM-Spearman, Pseudo-EMV, IFM et EMV complet). De plus, la copule à 2 paramètres **Gumbel-Clayton (BB1)** converge vers $\hat{\theta} = 0$ et $\hat{\delta} = 1{,}2314$, confirmant mathématiquement l'absence de dépendance dans la queue inférieure.
4. **Impact Actuariel sur les Mesures de Risque (Chapitres 1 & 4 — Solvabilité II)** :
   - Sur le débit confluent $L = X_1 + X_2$, la copule Gaussienne donne $\text{VaR}_{99,5\%} = 4\,008{,}5\ \text{m}^3/\text{s}$ et $\text{ES}_{99,5\%} = 4\,406{,}6\ \text{m}^3/\text{s}$, contre **$\text{VaR}_{99,5\%} = 4\,260{,}8$ à $4\,315{,}8\ \text{m}^3/\text{s}$** et **$\text{ES}_{99,5\%} = 4\,847{,}0$ à $4\,870{,}0\ \text{m}^3/\text{s}$** avec Gumbel / Survie de Clayton.
   - La probabilité d'une crue majeure dépassant $4\,000\ \text{m}^3/\text{s}$ à Lyon est **sous-estimée d'un facteur $1{,}5$ à $1{,}7$** par la copule Gaussienne (et d'un facteur $> 4{,}4$ sous hypothèse d'indépendance).

---

## 5. Plan conseillé pour la soutenance de 8 minutes (4 membres × 2 min)

- **Membre 1 (2 min) — Contexte actuariel, Données & Lois marginales** *(Figures 01 & 02)*
  - Problématique CatNat / SCR Solvabilité II à la Confluence de Lyon ($L = Q_{\text{Rhône}} + Q_{\text{Saône}}$), source officielle Hub'Eau ($n = 225$ épisodes déclusterisés 1987–2025).
  - Rejet de la loi normale univariée et bivariée (Shapiro-Wilk, Mahalanobis $\chi^2_2$) ; ajustement des marginales Log-Normale (Rhône) et Weibull (Saône).
- **Membre 2 (2 min) — Diagnostic de la dépendance & Motivation des copules** *(Figures 03 & 04)*
  - Limites de Pearson ; analyse de $\hat{\tau} = 0{,}184$ et $\hat{\rho}_S = 0{,}267$ sur les pseudo-observations $\hat{U}_{i,n}$.
  - Lecture du $K$-plot (dépendance positive) et surtout du **$\chi$-plot** + probabilités conditionnelles de queue : asymétrie physique nivo-glaciaire vs pluvial ($C \neq C^*$, $\lambda_U > 0$, $\lambda_L \approx 0$) $\implies$ motivation théorique de **Gumbel** et **Survie de Clayton**.
- **Membre 3 (2 min) — Estimation des paramètres (Semi-paramétrique vs Paramétrique)** *(Tableau `03`)*
  - Présentation des deux approches du cours : Semi-paramétrique (inversion de $\tau$ / $\rho_S$ et Pseudo-EMV) vs Paramétrique (IFM et EMV complet par théorème de Sklar).
  - Discussion de la stabilité des estimations ($\hat{\theta}_{\text{Gu}} \approx 1{,}23$, $\hat{\theta}_{\text{SurvCl}} \approx 0{,}46$) et convergence de BB1 vers Gumbel ($\hat{\theta}_{\text{BB1}} \to 0$).
- **Membre 4 (2 min) — Validation statistique & Impact QRM / Solvabilité II** *(Figures 05 & 06)*
  - Rejet de l'indépendance ($S_n^\Pi$), courbes de niveau $\hat{C}_n$ vs $C_{\hat{\theta}}$, test de **Cramér–von Mises** (qui rejette Clayton, Frank et la copule Gaussienne à $5\%$, mais valide Gumbel et Survie de Clayton) + sélection AIC/BIC.
  - Conclusion opérationnelle QRM : simulation Monte Carlo de $\text{VaR}_{99,5\%}$ (SCR SII), $\text{ES}_{99,5\%}$ et distorsion de Wang montrant le danger de sous-capitalisation du modèle Gaussien.
