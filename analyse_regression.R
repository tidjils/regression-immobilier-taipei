# =============================================================================
#  Régression linéaire multiple : prix de l'immobilier à Sindian (Taipei)
#  Données : UCI "Real estate valuation data set" (414 transactions, 2012-2013)
# =============================================================================

# --- Installation automatique des packages manquants ------------------------
packages <- c("dplyr", "bestNormalize", "nortest", "ggplot2", "GGally", "gridExtra")
manquants <- packages[!packages %in% rownames(installed.packages())]
if (length(manquants) > 0) install.packages(manquants)

# --- Packages -----------------------------------------------------------------
# MASS n'est pas attaché (on appelle MASS::stepAIC) pour éviter que sa fonction
# select() masque celle de dplyr.
library(dplyr)
library(bestNormalize)
library(nortest)
library(ggplot2)
library(GGally)
library(gridExtra)

dir.create("figures", showWarnings = FALSE)
dir.create("data", showWarnings = FALSE)

# Affiche un graphique et l'enregistre dans figures/
sauver <- function(graphe, nom, largeur = 7, hauteur = 5) {
  ggsave(file.path("figures", paste0(nom, ".png")), graphe,
         width = largeur, height = hauteur, dpi = 150)
  if (inherits(graphe, "gtable")) {
    grid::grid.newpage()
    grid::grid.draw(graphe)
  } else {
    print(graphe)
  }
}


# =============================================================================
# 1. Préparation des données
# =============================================================================

# 1.1 Chargement et renommage des colonnes
data <- read.csv("data/Real_estate.csv", check.names = FALSE) %>%
  rename(
    date          = `X1 transaction date`,
    age           = `X2 house age`,
    dist_mrt      = `X3 distance to the nearest MRT station`,
    nb_superettes = `X4 number of convenience stores`,
    latitude      = `X5 latitude`,
    longitude     = `X6 longitude`,
    prix          = `Y house price of unit area`
  )
head(data)

# 1.2 Mois de la transaction
# La date est codée en décimal : 2013.250 = mars 2013, 2013.500 = juin 2013.
# La partie décimale x 12 donne donc le numéro du mois ; 0 correspond à décembre
# (les ventes couvrent août 2012 -> juillet 2013, soit 12 mois distincts).
mois_fr <- c("janvier", "février", "mars", "avril", "mai", "juin", "juillet",
             "août", "septembre", "octobre", "novembre", "décembre")
num_mois <- round((data$date - floor(data$date)) * 12)
num_mois[num_mois == 0] <- 12
data$mois <- factor(mois_fr[num_mois], levels = mois_fr)
# En facteur, lm() crée lui-même les indicatrices (en retirant un mois de
# référence pour éviter la colinéarité avec l'intercept).

# 1.3 Normalité de Y
graphes_normalite <- function(x, titre) {
  df <- data.frame(x = x)
  p_cdf <- ggplot(df, aes(x)) +
    stat_ecdf(aes(color = "Empirique"), geom = "step") +
    stat_function(fun = pnorm, args = list(mean = mean(x), sd = sd(x)),
                  aes(color = "Normale théorique")) +
    scale_color_manual(NULL, values = c("Empirique" = "blue",
                                        "Normale théorique" = "red")) +
    labs(title = paste("Fonctions de répartition -", titre),
         x = "Valeur", y = "Probabilité cumulée") +
    theme_minimal() + theme(legend.position = "bottom")
  p_qq <- ggplot(df, aes(sample = x)) +
    stat_qq() +
    stat_qq_line(color = "red") +
    labs(title = paste("QQ-plot -", titre),
         x = "Quantiles théoriques", y = "Quantiles observés") +
    theme_minimal()
  arrangeGrob(p_cdf, p_qq, ncol = 2)
}

print(shapiro.test(data$prix))
# Test de Lilliefors = Kolmogorov-Smirnov corrigé quand la moyenne et
# l'écart-type sont estimés sur l'échantillon (le KS classique est trop permissif)
print(lillie.test(data$prix))
sauver(graphes_normalite(data$prix, "Y brut"), "1_normalite_avant", 11, 4.5)

# 1.4 Transformation de Yeo-Johnson
yj <- yeojohnson(data$prix)
print(yj)
data$prix_yj <- yj$x.t

print(shapiro.test(data$prix_yj))
print(lillie.test(data$prix_yj))
sauver(graphes_normalite(data$prix_yj, "Y transformé"), "1_normalite_apres", 11, 4.5)


# =============================================================================
# 2. Exploration des données
# =============================================================================

# 2.1 Densités de l'âge et de la distance au métro
p1 <- ggplot(data, aes(age)) +
  geom_density(fill = "steelblue", alpha = 0.5) +
  labs(title = "Âge du logement", x = "Âge (années)", y = "Densité") +
  theme_minimal()
p2 <- ggplot(data, aes(dist_mrt)) +
  geom_density(fill = "firebrick", alpha = 0.5) +
  labs(title = "Distance à la station de métro", x = "Distance (m)", y = "Densité") +
  theme_minimal()
sauver(arrangeGrob(p1, p2, ncol = 2), "2_densites", 11, 4.5)

# 2.2 Nombre de supérettes
sauver(
  ggplot(data, aes(factor(nb_superettes))) +
    geom_bar(fill = "orange", alpha = 0.8) +
    labs(title = "Nombre de supérettes à proximité",
         x = "Nombre de supérettes", y = "Fréquence") +
    theme_minimal(),
  "2_superettes"
)

# 2.3 Ventes par mois
sauver(
  ggplot(data, aes(mois)) +
    geom_bar(fill = "orange", color = "red") +
    labs(title = "Nombre de ventes par mois", x = NULL, y = "Nombre de ventes") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)),
  "2_mois"
)

# 2.4 Occurrences des positions (latitude, longitude)
occurrences <- count(data, latitude, longitude, name = "n")
sauver(
  ggplot(occurrences, aes(longitude, latitude, size = n, color = n)) +
    geom_point(alpha = 0.8) +
    scale_size_continuous(range = c(2, 10)) +
    scale_color_viridis_c() +
    labs(title = "Positions des logements vendus",
         x = "Longitude", y = "Latitude", size = "Ventes", color = "Ventes") +
    theme_minimal(),
  "2_carte"
)

# 2.5 Paires de covariables
sauver(
  ggpairs(dplyr::select(data, age, dist_mrt, nb_superettes, latitude, longitude)),
  "2_paires", 10, 9
)

# Jeu de données final (créé APRÈS l'exploration, mais l'exploration n'utilise
# que `data` : l'ordre d'exécution n'a donc plus d'effet sur les résultats)
final_data <- dplyr::select(data, age, dist_mrt, nb_superettes,
                            latitude, longitude, mois, prix_yj)
write.csv(final_data, "data/final_data.csv", row.names = FALSE, fileEncoding = "UTF-8")


# =============================================================================
# 3. Modélisation
# =============================================================================

# Décomposition de la variance : SCT = SCE + SCR
decomposition <- function(modele) {
  y   <- model.response(model.frame(modele))
  sct <- sum((y - mean(y))^2)
  scr <- sum(residuals(modele)^2)
  c(SCT = sct, SCE = sct - scr, SCR = scr,
    R2 = 1 - scr / sct, R2_ajuste = summary(modele)$adj.r.squared)
}

# 3.1 Modèle complet
modele_complet <- lm(prix_yj ~ ., data = final_data)
summary(modele_complet)

# 3.2 Sélection de variables par AIC (pas à pas, dans les deux sens)
modele_simplifie <- MASS::stepAIC(modele_complet, direction = "both", trace = FALSE)
summary(modele_simplifie)
cat("Variables retenues :", attr(terms(modele_simplifie), "term.labels"), "\n")

# 3.3 Comparaison des deux modèles
print(round(rbind(complet   = decomposition(modele_complet),
                  simplifie = decomposition(modele_simplifie)), 4))
# Test F des modèles emboîtés : les variables retirées apportent-elles quelque chose ?
print(anova(modele_simplifie, modele_complet))

# 3.4 Intervalles de confiance à 95 % des coefficients
ic <- confint(modele_simplifie, level = 0.95)
print(ic)

ic_df <- data.frame(variable   = rownames(ic),
                    estimation = coef(modele_simplifie),
                    bas        = ic[, 1],
                    haut       = ic[, 2]) %>%
  filter(variable != "(Intercept)")

# Une facette par coefficient : leurs ordres de grandeur sont très différents
sauver(
  ggplot(ic_df, aes(y = 0)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_segment(aes(x = bas, xend = haut, yend = 0), linewidth = 0.8) +
    geom_point(aes(x = estimation), color = "steelblue", size = 2.5) +
    facet_wrap(~ variable, scales = "free_x", ncol = 3) +
    labs(title = "Coefficients estimés et IC à 95 %", x = "Valeur", y = NULL) +
    theme_minimal() +
    theme(axis.text.y = element_blank()),
  "3_intervalles_confiance", 10, 7
)


# =============================================================================
# 4. Diagnostic des résidus (modèle simplifié)
# =============================================================================

t_star <- rstudent(modele_simplifie)
diag_df <- data.frame(indice = seq_along(t_star),
                      ajuste = fitted(modele_simplifie),
                      t_star = t_star)

# 4.1 Indépendance : résidus successifs (T*(i-1), T*(i))
# (ordre des lignes du fichier, qui n'est pas l'ordre chronologique)
successifs <- data.frame(precedent = head(t_star, -1), courant = tail(t_star, -1))
sauver(
  ggplot(successifs, aes(precedent, courant)) +
    geom_point(color = "steelblue", alpha = 0.7) +
    geom_hline(yintercept = 0, color = "red") +
    geom_vline(xintercept = 0, color = "red") +
    labs(title = sprintf("Résidus successifs (corrélation = %.3f)",
                         cor(successifs$precedent, successifs$courant)),
         x = "T*(i-1)", y = "T*(i)") +
    theme_minimal(),
  "4_residus_successifs"
)

# 4.2 Homoscédasticité : valeurs ajustées vs résidus studentisés
sauver(
  ggplot(diag_df, aes(ajuste, t_star)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
    labs(title = "Valeurs ajustées vs résidus studentisés",
         x = "Valeurs ajustées (Ŷ)", y = "Résidus studentisés (T*)") +
    theme_minimal(),
  "4_ajuste_vs_residus"
)

# 4.3 Normalité des résidus
sauver(
  ggplot(diag_df, aes(sample = t_star)) +
    stat_qq() +
    stat_qq_line(color = "red") +
    labs(title = "QQ-plot des résidus studentisés",
         x = "Quantiles théoriques", y = "Quantiles des résidus") +
    theme_minimal(),
  "4_qqplot_residus"
)

# 4.4 Valeurs aberrantes : (i, T*) avec les seuils de Student à 95 %
n <- nobs(modele_simplifie)
p <- length(coef(modele_simplifie))
seuil <- qt(0.975, df = n - p - 1)
aberrantes <- which(abs(t_star) > seuil)
cat(length(aberrantes), "observations hors des seuils ±", round(seuil, 3),
    "(", round(100 * length(aberrantes) / n, 1), "% ; environ 5 % attendus )\n")

sauver(
  ggplot(diag_df, aes(indice, t_star, color = abs(t_star) > seuil)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = c(-seuil, seuil), color = "red", linetype = "dashed") +
    scale_color_manual(values = c(`FALSE` = "grey30", `TRUE` = "red"), guide = "none") +
    labs(title = "Résidus studentisés et seuils à 95 %",
         x = "Indice de l'observation", y = "Résidus studentisés (T*)") +
    theme_minimal(),
  "4_residus_seuils"
)


# =============================================================================
# 5. Prédiction pour un nouveau logement
# =============================================================================

nouvelle_obs <- data.frame(
  age           = 52.6,
  dist_mrt      = 11,
  nb_superettes = 6,
  latitude      = 24.950,
  longitude     = mean(data$longitude),  # non fournie : valeur moyenne
  mois          = factor("juin", levels = mois_fr)
)

# Sur l'échelle transformée
ic_moyenne <- predict(modele_simplifie, nouvelle_obs, interval = "confidence", level = 0.95)
ip_logement <- predict(modele_simplifie, nouvelle_obs, interval = "prediction", level = 0.95)

# Retour à l'échelle réelle du prix. La transformation étant croissante,
# on peut l'inverser borne par borne.
inverse_yj <- function(v) predict(yj, newdata = v, inverse = TRUE)

resultats <- rbind(
  "IC 95 % du prix moyen"           = inverse_yj(ic_moyenne[1, ]),
  "IP 95 % pour ce logement précis" = inverse_yj(ip_logement[1, ])
)
colnames(resultats) <- c("prévision", "borne inf", "borne sup")
cat("\nPrix prédit (en 10 000 TWD / ping) :\n")
print(round(resultats, 2))

# Attention : extrapolation. Le logement a 52,6 ans (max observé : 43,8 ans)
# et se trouve à 11 m du métro (min observé : 23 m).
cat("Âge max observé :", max(data$age), "| distance min observée :", min(data$dist_mrt), "\n")


# =============================================================================
# 6. Amélioration du modèle
# =============================================================================
# Le R² seul n'est pas un bon juge : il augmente dès qu'on ajoute une variable.
# On mesure donc aussi le R² en validation croisée (10 plis) : le modèle est
# ajusté sur 9/10 des données et évalué sur le 1/10 qu'il n'a pas vu.

r2_cv <- function(formule, donnees, k = 10, graine = 42) {
  set.seed(graine)
  plis <- sample(rep(1:k, length.out = nrow(donnees)))
  y <- model.response(model.frame(formule, donnees))
  pred <- numeric(nrow(donnees))
  for (i in 1:k) {
    m <- lm(formule, data = donnees[plis != i, ])
    pred[plis == i] <- predict(m, newdata = donnees[plis == i, ])
  }
  1 - sum((y - pred)^2) / sum((y - mean(y))^2)
}

# Les deux ventes très aberrantes repérées en 4.4 (|T*| > 5 : n° 271 et 114)
tres_aberrantes <- which(abs(t_star) > 5)
print(data[tres_aberrantes, c("age", "dist_mrt", "nb_superettes", "prix")])

f_reference <- formula(modele_simplifie)
f_log       <- prix_yj ~ age + log(dist_mrt) + nb_superettes + latitude + mois
f_ameliore  <- prix_yj ~ age + I(age^2) + log(dist_mrt) + nb_superettes + latitude + mois

candidats <- list(
  "Modèle AIC (référence)"         = list(f_reference, final_data),
  "+ log(distance)"                = list(f_log,       final_data),
  "+ âge²"                         = list(f_ameliore,  final_data),
  "+ sans les 2 ventes aberrantes" = list(f_ameliore,  final_data[-tres_aberrantes, ])
)
comparaison <- t(sapply(candidats, function(cand) {
  ajuste <- lm(cand[[1]], data = cand[[2]])
  c(R2        = summary(ajuste)$r.squared,
    R2_ajuste = summary(ajuste)$adj.r.squared,
    R2_CV     = r2_cv(cand[[1]], cand[[2]]))
}))
print(round(comparaison, 3))

# - log(distance) : passer de 50 à 500 m du métro change beaucoup le prix,
#   passer de 4000 à 4500 m presque rien -> effet non linéaire.
# - âge² : le prix baisse avec l'âge puis remonte un peu (courbe en U).
# - retirer 2 ventes aux prix incohérents est justifié par leurs résidus,
#   mais doit être signalé.

modele_ameliore <- lm(f_ameliore, data = final_data[-tres_aberrantes, ])
summary(modele_ameliore)

sauver(
  ggplot(data.frame(ajuste = fitted(modele_ameliore), t_star = rstudent(modele_ameliore)),
         aes(ajuste, t_star)) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
    labs(title = "Modèle amélioré : valeurs ajustées vs résidus studentisés",
         x = "Valeurs ajustées (Ŷ)", y = "Résidus studentisés (T*)") +
    theme_minimal(),
  "6_modele_ameliore_residus"
)


# =============================================================================
# 7. Le piège du R² sans constante
# =============================================================================
# Sans constante (lm(y ~ . - 1)), R ne calcule plus le R² de la même façon :
#   avec constante : R² = 1 - SCR / somme((y - moyenne)^2)  -> référence : prédire la moyenne
#   sans constante : R² = 1 - SCR / somme(y^2)              -> référence : prédire 0
# Comme somme(y^2) = somme((y - moyenne)^2) + n * moyenne^2, le dénominateur
# explose dès que les y sont loin de 0 : le R² (et le R² ajusté) s'envole
# sans que le modèle soit meilleur.
# (On utilise Y transformé NON standardisé, de moyenne ~12 ; avec Y standardisé,
#  de moyenne 0, les deux formules coïncident et le phénomène disparaît.)

piege <- final_data %>%
  mutate(y = yeojohnson(data$prix, standardize = FALSE)$x.t)

resume_modele <- function(m) {
  s <- summary(m)
  c(R2 = s$r.squared, R2_ajuste = s$adj.r.squared,
    SCR = sum(residuals(m)^2), sigma = s$sigma, AIC = AIC(m))
}

f_avec <- y ~ age + dist_mrt + nb_superettes + latitude
tableau_piege <- rbind(
  # Cas A : sans les mois, retirer la constante contraint vraiment le modèle
  "A. avec constante"            = resume_modele(lm(f_avec, data = piege)),
  "A. sans constante"            = resume_modele(lm(update(f_avec, . ~ . - 1), data = piege)),
  # Cas B : avec le facteur mois, R remet les 12 mois quand on retire la
  # constante -> c'est EXACTEMENT le même modèle (mêmes prédictions, même SCR),
  # seule la formule du R² change
  "B. avec constante + mois"     = resume_modele(lm(update(f_avec, . ~ . + mois), data = piege)),
  "B. sans constante + mois"     = resume_modele(lm(update(f_avec, . ~ . + mois - 1), data = piege))
)
print(round(tableau_piege, 4))

# Lecture :
# - Cas A : le R² ajusté passe d'environ 0,62 à 0,98 alors que la SCR, sigma et
#   l'AIC AUGMENTENT : le modèle sans constante est objectivement moins bon.
# - Cas B : SCR, sigma et AIC sont identiques, mais le R² passe de 0,65 à 0,98.
#   Même modèle, autre formule.
# Conclusion : on ne compare jamais le R² d'un modèle avec constante à celui
# d'un modèle sans constante. On compare la SCR, sigma, l'AIC ou le R² en
# validation croisée.

# Preuve par l'absurde : un modèle qui prédit la moyenne pour tout le monde
# n'explique rien (R² = 0), mais la formule « sans constante » lui donnerait :
y_piege <- piege$y
cat("R² 'sans constante' d'un modèle qui ne sait rien :",
    round(1 - sum((y_piege - mean(y_piege))^2) / sum(y_piege^2), 3), "\n")
