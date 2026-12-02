# Régression linéaire multiple : prix de l'immobilier à Taipei

Projet de modélisation statistique en R. L'objectif est d'expliquer et de prédire le prix au m² de logements à Sindian (Nouveau Taipei, Taïwan) à partir de leur âge, de leur accessibilité et de leur localisation. Le projet montre aussi **pourquoi un R² proche de 1 n'est pas forcément le signe d'un bon modèle**.

## Données

[Real estate valuation data set](https://archive.ics.uci.edu/dataset/477/real+estate+valuation+data+set) (UCI Machine Learning Repository) : 414 transactions réalisées entre août 2012 et juillet 2013, dans `data/Real_estate.csv`.

| Variable | Description |
|---|---|
| `X1` | Date de la transaction (format décimal : 2013.250 = mars 2013) |
| `X2` | Âge du logement (années) |
| `X3` | Distance à la station de métro (MRT) la plus proche (m) |
| `X4` | Nombre de supérettes à proximité |
| `X5`, `X6` | Latitude, longitude |
| `Y` | Prix par unité de surface (10 000 TWD / ping, 1 ping ≈ 3,3 m²) |

## Démarche

1. **Préparation** : le mois de vente est extrait de la date décimale et traité comme une variable qualitative.
2. **Normalité de Y** : test de Shapiro-Wilk, test de Lilliefors et QQ-plot, puis **transformation de Yeo-Johnson** (`bestNormalize`).
3. **Exploration** : distributions, ventes par mois, carte des positions, matrice de corrélations.
4. **Modélisation** : régression complète, sélection de variables par AIC (`stepAIC`), décomposition de la variance, intervalles de confiance des coefficients.
5. **Diagnostic des résidus studentisés** : indépendance, homoscédasticité, normalité, valeurs aberrantes.
6. **Prédiction** d'un nouveau logement, avec un intervalle de confiance et un intervalle de prédiction, ramenés à l'échelle réelle du prix.
7. **Amélioration du modèle**, évaluée par validation croisée.
8. **Le piège du R² sans constante.**

## Principaux résultats

**Normalité.** Y est asymétrique vers la droite (Shapiro p ≈ 5·10⁻⁷). La transformation de Yeo-Johnson (λ ≈ 0,58, proche d'une racine carrée) supprime cette asymétrie. À noter : le test de Kolmogorov-Smirnov classique ne rejette pas la normalité de Y brut (p ≈ 0,76), car il est trop permissif quand la moyenne et l'écart-type sont estimés sur l'échantillon. C'est pourquoi on utilise le test de Lilliefors.

**Modèle.** L'AIC ne retire que la longitude, qui n'apporte rien une fois la latitude et la distance au métro connues. Le modèle retenu explique environ **65 % de la variance** (R² ajusté ≈ 0,64). Le prix est plus élevé quand le logement est récent, proche du métro, entouré de supérettes et situé plus au nord. La distance au métro est l'effet le plus fort.

**Résidus.** Ils sont indépendants et de variance constante. Deux ventes très aberrantes (n° 271 à 117,5 et n° 114 à 7,6) dégradent leur normalité.

**Prédiction.** Pour le logement demandé, on obtient un prix d'environ 34. L'intervalle de prédiction à 95 % va d'environ 20 à 52. Attention : ce logement est **hors du domaine observé** (52,6 ans alors que le maximum est de 43,8 ans, et 11 m du métro alors que le minimum est de 23 m). Il s'agit donc d'une extrapolation.

**Amélioration** (valeurs approximatives, le R² CV dépend du découpage aléatoire) :

| Modèle | R² ajusté | R² en validation croisée |
|---|---|---|
| Modèle AIC | 0,64 | 0,61 |
| + log(distance au métro) | 0,69 | 0,68 |
| + âge² | 0,71 | 0,69 |
| + sans les 2 ventes aberrantes | **0,75** | **0,74** |

## Le piège du R² proche de 1

Si on retire la constante (`lm(y ~ . - 1)`), le R² ajusté passe d'environ **0,64 à 0,98**. Pourtant, le modèle n'est pas meilleur.

R change de formule sans prévenir :

- avec constante : R² = 1 − SCR / Σ(yᵢ − ȳ)². La référence est « prédire la moyenne pour tout le monde ».
- sans constante : R² = 1 − SCR / Σyᵢ². La référence est « prédire 0 pour tout le monde ».

Comme Σyᵢ² = Σ(yᵢ − ȳ)² + n·ȳ², le dénominateur explose dès que les valeurs de Y sont loin de 0. Un modèle qui prédit la moyenne pour tous les logements, et qui n'explique donc rien, obtiendrait R² ≈ 0,95 avec cette formule.

| Modèle (Y Yeo-Johnson non standardisé) | R² ajusté | SCR | AIC |
|---|---|---|---|
| Sans les mois, avec constante | 0,62 | **1 307** | **meilleur** |
| Sans les mois, **sans** constante | **0,98** | 1 430 | moins bon |
| Avec les mois, avec constante | 0,64 | 1 232 | identique |
| Avec les mois, **sans** constante | **0,98** | 1 232 | identique |

- **Sans les mois**, le R² ajusté s'envole alors que l'erreur augmente : le modèle est objectivement moins bon.
- **Avec le facteur mois**, R remet les 12 mois quand on retire la constante. C'est exactement le même modèle (mêmes prédictions, même SCR), seul le R² affiché change.

On ne compare donc jamais le R² d'un modèle avec constante à celui d'un modèle sans constante. Pour juger un modèle, on regarde la **SCR** (ou σ), l'**AIC** et l'erreur en **validation croisée**. Un R² très proche de 1 sur des données réelles doit faire soupçonner un modèle sans constante, une fuite de données (la variable à prédire présente parmi les variables explicatives) ou du surajustement.

## Structure

```
.
├── analyse_regression.R   # script complet
├── data/Real_estate.csv   # données
└── figures/               # graphiques générés par le script
```

## Exécution

```r
install.packages(c("dplyr", "bestNormalize", "nortest",
                   "ggplot2", "GGally", "gridExtra"))
# MASS est fourni avec R
```

Ouvrez R à la racine du projet (dans RStudio : *Session → Set Working Directory → To Source File Location*), puis lancez :

```r
source("analyse_regression.R")
```

## Aperçu

| Normalité de Y après transformation | Corrélations entre covariables |
|---|---|
| ![](figures/1_normalite_apres.png) | ![](figures/2_paires.png) |

| Résidus studentisés et valeurs aberrantes | Coefficients et IC à 95 % |
|---|---|
| ![](figures/4_residus_seuils.png) | ![](figures/3_intervalles_confiance.png) |

La distance au métro et la longitude sont fortement corrélées (−0,81), ce qui explique que l'AIC retire la longitude : elle n'apporte presque aucune information supplémentaire.

## Source des données

Yeh, I. C., & Hsu, T. K. (2018). *Building real estate valuation models with comparative approach through case-based reasoning*. Applied Soft Computing, 65, 260-271.
