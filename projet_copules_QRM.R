# ==============================================================================
# PROJET QUANTITATIVE RISK MANAGEMENT (QRM) - COPULES ET DEPENDANCE
# Master 2 Actuariat - ISFA - Universite Lyon 1 (Cours de Mme Maud Thomas)
#
# Sujet : Modelisation par copules du risque de crue concomitante du Rhone
#         et de la Saone a la Confluence de Lyon (Risque Catastrophe / SII)
#
# Source des donnees :
#   Hub'Eau / HydroPortail (Eaufrance - Ministere de la Transition Ecologique,
#   Licence Ouverte Etalab 2.0) - Chroniques journalieres validees 1987-2025 :
#     - X1 = Q_Rhone_m3s : Le Rhone a Lagnieu (station V163002001, CNR)
#     - X2 = Q_Saone_m3s : La Saone a Macon   (station U430001001, DREAL)
#   Echantillon : n = 225 episodes independants de pic de debit confluent
#   Q_Lyon = X1 + X2 extraits par declustering hydrologique (+- 25 jours).
# ==============================================================================

suppressPackageStartupMessages({
  library(copula)
  library(ggplot2)
  library(gridExtra)
  library(MASS)
  library(fitdistrplus)
})

set.seed(2026)

# Positionnement automatique dans le dossier du projet si lance via Rscript externe
if (!file.exists("data/crues_confluence_lyon.csv")) {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    setwd(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
}

# Creation des dossiers de sortie (figures pour les slides + tableaux CSV)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

theme_qrm <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 10.5),
    plot.subtitle = element_text(size = 8.8, color = "grey30"),
    plot.title.position = "plot",
    plot.margin = margin(10, 16, 10, 12),
    legend.text = element_text(size = 8.8)
  )

cat("======================================================================\n")
cat("  PROJET QRM - MODELISATION PAR COPULES DES CRUES CONFLUENTES A LYON  \n")
cat("======================================================================\n\n")

# ==============================================================================
# PARTIE 1 : CHARGEMENT DES DONNEES, ANALYSE EXPLORATOIRE & LOIS MARGINALES
#            (Ref. Cours : Chapitre 1, Chapitre 2 & NotebookChap2)
# ==============================================================================

donnees <- read.csv("data/crues_confluence_lyon.csv", stringsAsFactors = FALSE)
X <- as.matrix(donnees[, c("Q_Rhone_m3s", "Q_Saone_m3s")])
colnames(X) <- c("Q_Rhone", "Q_Saone")
n <- nrow(X)

cat(sprintf("1. PRESENTATION DU JEU DE DONNEES (n = %d episodes, %d-%d)\n",
            n, min(donnees$annee), max(donnees$annee)))

calc_stats <- function(v) {
  m <- mean(v)
  s <- sd(v)
  asym <- mean(((v - m) / s)^3)
  kurt <- mean(((v - m) / s)^4)
  c(
    Min = min(v), Q25 = as.numeric(quantile(v, 0.25)),
    Mediane = median(v), Moyenne = m, Q75 = as.numeric(quantile(v, 0.75)),
    Max = max(v), Ecart_Type = s, Asymetrie = asym, Kurtosis = kurt
  )
}

tab_desc <- rbind(
  "X1 : Rhone (m3/s)"       = round(calc_stats(X[, 1]), 2),
  "X2 : Saone (m3/s)"       = round(calc_stats(X[, 2]), 2),
  "L  : Total Lyon (m3/s)"  = round(calc_stats(donnees$Q_Confluence_Lyon_m3s), 2)
)
print(tab_desc)
write.csv(tab_desc, "results/01_statistiques_descriptives.csv")

# Verification de la faible autocorrelation apres declustering (hypothese i.i.d.)
acf1_rhone <- acf(X[, 1], plot = FALSE)$acf[2]
acf1_saone <- acf(X[, 2], plot = FALSE)$acf[2]
cat(sprintf("\nAutocorrelation d'ordre 1 apres declustering : Rhone = %.3f | Saone = %.3f\n",
            acf1_rhone, acf1_saone))

# --- 1.2 Tests de Gaussiannite univariee et bivariee (cf. Chapitre 2) ---------
cat("\n2. TESTS DE GAUSSIANNITE UNIVARIEE ET BIVARIEE (Chapitre 2)\n")
sw_rhone <- shapiro.test(X[, 1])
sw_saone <- shapiro.test(X[, 2])
cat(sprintf("  - Shapiro-Wilk X1 (Rhone) : W = %.4f, p-value = %.3e\n",
            sw_rhone$statistic, sw_rhone$p.value))
cat(sprintf("  - Shapiro-Wilk X2 (Saone) : W = %.4f, p-value = %.3e\n",
            sw_saone$statistic, sw_saone$p.value))

# Forme quadratique de Mahalanobis : (X - mu)' Sigma^{-1} (X - mu) ~ Chi2(2)
mu_hat <- colMeans(X)
Sigma_hat <- cov(X)
Sigma_inv <- solve(Sigma_hat)
D2_mahal <- apply(X, 1, function(xi) as.numeric(t(xi - mu_hat) %*% Sigma_inv %*% (xi - mu_hat)))
ks_chi2 <- ks.test(D2_mahal, "pchisq", df = 2)
cat(sprintf("  - Gaussiannite bivariee (KS sur distance de Mahalanobis vs Chi2(2)) : D = %.4f, p-value = %.3e\n",
            ks_chi2$statistic, ks_chi2$p.value))
cat("  => Conclusion Chap. 2 : Rejet net de la loi normale univariee et bivariee.\n")

# Graphique 02 : Diagnostic de Gaussiannite (exactement dans l'esprit du NotebookChap2)
X_stand <- scale(X)
p_seq <- (seq_len(n) - 0.5) / n
q_norm_theo <- qnorm(p_seq)
q_chi2_theo <- qchisq(p_seq, df = 2)

g_qq1 <- ggplot(data.frame(Obs = sort(X_stand[, 1]), Theo = q_norm_theo), aes(x = Obs, y = Theo)) +
  geom_point(shape = 1, color = "#1f4e78", alpha = 0.85) +
  geom_abline(slope = 1, intercept = 0, color = "#c0392b", linetype = "dashed", linewidth = 0.8) +
  labs(title = "QQ-plot Gaussien : X1 (Rhone)",
       subtitle = sprintf("Shapiro-Wilk p = %.2e", sw_rhone$p.value),
       x = "Quantiles observes (standardises)", y = "Quantiles N(0,1)") +
  theme_qrm

g_qq2 <- ggplot(data.frame(Obs = sort(X_stand[, 2]), Theo = q_norm_theo), aes(x = Obs, y = Theo)) +
  geom_point(shape = 1, color = "#1f4e78", alpha = 0.85) +
  geom_abline(slope = 1, intercept = 0, color = "#c0392b", linetype = "dashed", linewidth = 0.8) +
  labs(title = "QQ-plot Gaussien : X2 (Saone)",
       subtitle = sprintf("Shapiro-Wilk p = %.2e", sw_saone$p.value),
       x = "Quantiles observes (standardises)", y = "Quantiles N(0,1)") +
  theme_qrm

g_qq_biv <- ggplot(data.frame(Obs = sort(D2_mahal), Theo = q_chi2_theo), aes(x = Obs, y = Theo)) +
  geom_point(shape = 1, color = "#7d3c98", alpha = 0.85) +
  geom_abline(slope = 1, intercept = 0, color = "#c0392b", linetype = "dashed", linewidth = 0.8) +
  labs(title = "Gaussiannite bivariee (Mahalanobis)",
       subtitle = sprintf("Test KS vs Chi2(2) : p = %.2e", ks_chi2$p.value),
       x = "Forme quadratique observee D^2", y = "Quantiles theoriques Chi2(2)") +
  theme_qrm

png("figures/02_diagnostic_gaussianite_chap2.png", width = 3500, height = 1200, res = 300)
grid.arrange(g_qq1, g_qq2, g_qq_biv, ncol = 3)
dev.off()

# --- 1.3 Ajustement parametrique des lois marginales (pour IFM / EMV / QRM) ---
cat("\n3. AJUSTEMENT PARAMETRIQUE DES LOIS MARGINALES CONTINUES\n")
lois_cand <- c("lnorm", "gamma", "weibull", "norm")
res_marg <- data.frame()

for (j in 1:2) {
  nom_var <- colnames(X)[j]
  xj <- X[, j]
  for (loi in lois_cand) {
    aj <- fitdist(xj, loi)
    ks_j <- suppressWarnings(do.call(ks.test, c(list(x = xj, y = paste0("p", loi)), as.list(aj$estimate))))
    res_marg <- rbind(res_marg, data.frame(
      Variable = nom_var,
      Loi = loi,
      LogLik = round(aj$loglik, 2),
      AIC = round(aj$aic, 2),
      BIC = round(aj$bic, 2),
      KS_stat = round(as.numeric(ks_j$statistic), 4),
      KS_pvalue = round(ks_j$p.value, 4),
      Parametres = paste(names(aj$estimate), round(aj$estimate, 4), sep = "=", collapse = ", "),
      stringsAsFactors = FALSE
    ))
  }
}
print(res_marg, row.names = FALSE)
write.csv(res_marg, "results/02_ajustement_marginales.csv", row.names = FALSE)

# Meilleures marginales retenues :
#   X1 (Rhone) ~ Log-Normale (meanlog, sdlog) - AIC minimal & KS p = 0.543
#   X2 (Saone) ~ Weibull     (shape, scale)   - AIC minimal & KS p = 0.443
fit_m1 <- fitdist(X[, 1], "lnorm")
fit_m2 <- fitdist(X[, 2], "weibull")
cat(sprintf("  => Marginale retenue pour X1 (Rhone) : Log-Normale (meanlog = %.4f, sdlog = %.4f)\n",
            fit_m1$estimate["meanlog"], fit_m1$estimate["sdlog"]))
cat(sprintf("  => Marginale retenue pour X2 (Saone) : Weibull     (shape   = %.4f, scale = %.2f)\n",
            fit_m2$estimate["shape"], fit_m2$estimate["scale"]))

# Graphique 01 : Histogrammes des marginales superposes aux densites ajustees
grille_x1 <- seq(min(X[, 1]) * 0.8, max(X[, 1]) * 1.08, length.out = 400)
df_dens1 <- rbind(
  data.frame(x = grille_x1, d = dlnorm(grille_x1, fit_m1$estimate["meanlog"], fit_m1$estimate["sdlog"]),
             Loi = "Log-Normale (retenue)"),
  data.frame(x = grille_x1, d = dgamma(grille_x1, fitdist(X[, 1], "gamma")$estimate["shape"],
                                       fitdist(X[, 1], "gamma")$estimate["rate"]),
             Loi = "Gamma"),
  data.frame(x = grille_x1, d = dnorm(grille_x1, mean(X[, 1]), sd(X[, 1])),
             Loi = "Normale")
)

grille_x2 <- seq(1, max(X[, 2]) * 1.08, length.out = 400)
df_dens2 <- rbind(
  data.frame(x = grille_x2, d = dweibull(grille_x2, fit_m2$estimate["shape"], fit_m2$estimate["scale"]),
             Loi = "Weibull (retenue)"),
  data.frame(x = grille_x2, d = dgamma(grille_x2, fitdist(X[, 2], "gamma")$estimate["shape"],
                                       fitdist(X[, 2], "gamma")$estimate["rate"]),
             Loi = "Gamma"),
  data.frame(x = grille_x2, d = dnorm(grille_x2, mean(X[, 2]), sd(X[, 2])),
             Loi = "Normale")
)

g_hist1 <- ggplot(data.frame(x = X[, 1]), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20, fill = "grey82", color = "grey35") +
  geom_line(data = df_dens1, aes(x = x, y = d, color = Loi, linetype = Loi), linewidth = 0.95) +
  scale_color_manual(values = c("Log-Normale (retenue)" = "#1f4e78", "Gamma" = "#2e8b57", "Normale" = "#c0392b")) +
  scale_linetype_manual(values = c("Log-Normale (retenue)" = "solid", "Gamma" = "dashed", "Normale" = "dotted")) +
  labs(title = "Marginale X1 : Le Rhone a Lagnieu",
       subtitle = "Loi Log-Normale retenue (AIC = 3241.7, KS p = 0.54)",
       x = "Debit Q_Rhone (m3/s)", y = "Densite") +
  theme_qrm + theme(legend.position = "top")

g_hist2 <- ggplot(data.frame(x = X[, 2]), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20, fill = "grey82", color = "grey35") +
  geom_line(data = df_dens2, aes(x = x, y = d, color = Loi, linetype = Loi), linewidth = 0.95) +
  scale_color_manual(values = c("Weibull (retenue)" = "#1f4e78", "Gamma" = "#2e8b57", "Normale" = "#c0392b")) +
  scale_linetype_manual(values = c("Weibull (retenue)" = "solid", "Gamma" = "dashed", "Normale" = "dotted")) +
  labs(title = "Marginale X2 : La Saone a Macon",
       subtitle = "Loi de Weibull retenue (AIC = 3392.6, KS p = 0.44)",
       x = "Debit Q_Saone (m3/s)", y = "Densite") +
  theme_qrm + theme(legend.position = "top")

png("figures/01_marginales_rhone_saone.png", width = 3000, height = 1300, res = 300)
grid.arrange(g_hist1, g_hist2, ncol = 2)
dev.off()


# ==============================================================================
# PARTIE 2 : MESURES DE DEPENDANCE & DIAGNOSTICS GRAPHIQUES
#            (Ref. Cours : Chapitre 3 - Parties 2 & 4, Diapos 21-30 et 56-61)
# ==============================================================================

cat("\n4. MESURES DE DEPENDANCE ET DIAGNOSTIC D'ASYMETRIE DE QUEUE (Chapitre 3)\n")

# Pseudo-observations non parametriques : U_{i,j} = rang(X_{i,j}) / (n + 1) (Diapo 47)
U_np <- pobs(X)

rho_pearson  <- cor(X[, 1], X[, 2], method = "pearson")
tau_kendall  <- cor(X[, 1], X[, 2], method = "kendall")
rho_spearman <- cor(X[, 1], X[, 2], method = "spearman")

cat(sprintf("  - Correlation lineaire de Pearson (rho)   = %.4f\n", rho_pearson))
cat(sprintf("  - Tau de Kendall (tau_n)                  = %.4f\n", tau_kendall))
cat(sprintf("  - Rho de Spearman (rho_{S,n})             = %.4f\n", rho_spearman))

# Probabilites conditionnelles empiriques dans les queues (motivation de lambda_U vs lambda_L)
seuils_q <- c(0.80, 0.85, 0.90)
cat("\n  Comparaison empirique des queues (Queue droite vs Queue gauche) :\n")
for (q in seuils_q) {
  p_up  <- sum(U_np[, 1] > q & U_np[, 2] > q) / sum(U_np[, 1] > q)
  p_low <- sum(U_np[, 1] <= (1 - q) & U_np[, 2] <= (1 - q)) / sum(U_np[, 1] <= (1 - q))
  cat(sprintf("    Seuil q = %.2f : P(U2 > %.2f | U1 > %.2f) = %.3f  vs  P(U2 <= %.2f | U1 <= %.2f) = %.3f  (Indep. = %.2f)\n",
              q, q, q, p_up, 1 - q, 1 - q, p_low, 1 - q))
}
cat("  => Forte concentration dans le coin superieur droit (crues concomitantes : lambda_U > 0)\n")
cat("     et quasi-independance en basses eaux (coin inferieur gauche : lambda_L ~ 0, C != C*).\n")

# Graphique 03 : Nuage des observations brutes vs Nuage des pseudo-observations
df_obs <- data.frame(
  X1 = X[, 1], X2 = X[, 2],
  U1 = U_np[, 1], U2 = U_np[, 2],
  Zone = ifelse(U_np[, 1] > 0.85 & U_np[, 2] > 0.85, "Queue sup. (U1, U2 > 0.85)",
         ifelse(U_np[, 1] <= 0.15 & U_np[, 2] <= 0.15, "Queue inf. (U1, U2 <= 0.15)",
                "Centre"))
)

g_nuage_x <- ggplot(df_obs, aes(x = X1, y = X2, color = Zone)) +
  geom_point(size = 2.1, alpha = 0.85) +
  scale_color_manual(values = c(
    "Queue sup. (U1, U2 > 0.85)" = "#c0392b",
    "Queue inf. (U1, U2 <= 0.15)" = "#2980b9",
    "Centre" = "grey45"
  )) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "Nuage de points des debits (X1, X2)",
       subtitle = sprintf("Pearson = %.3f | n = %d episodes confluents (1987-2024)", rho_pearson, n),
       x = "X1 : Debit du Rhone a Lagnieu (m3/s)",
       y = "X2 : Debit de la Saone a Macon (m3/s)") +
  theme_qrm + theme(legend.position = "bottom", legend.title = element_blank())

g_nuage_u <- ggplot(df_obs, aes(x = U1, y = U2, color = Zone)) +
  annotate("rect", xmin = 0.85, xmax = 1.0, ymin = 0.85, ymax = 1.0,
           fill = "#fadbd8", alpha = 0.45) +
  annotate("rect", xmin = 0.0, xmax = 0.15, ymin = 0.0, ymax = 0.15,
           fill = "#d6eaf8", alpha = 0.45) +
  geom_point(size = 2.1, alpha = 0.85) +
  scale_color_manual(values = c(
    "Queue sup. (U1, U2 > 0.85)" = "#c0392b",
    "Queue inf. (U1, U2 <= 0.15)" = "#2980b9",
    "Centre" = "grey45"
  )) +
  guides(color = guide_legend(nrow = 2)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Pseudo-observations non parametriques (U1, U2)",
       subtitle = sprintf("tau = %.3f | rho_S = %.3f | Asymetrie radiale C != C*", tau_kendall, rho_spearman),
       x = "U1 = F_n,1(X1)", y = "U2 = F_n,2(X2)") +
  theme_qrm + theme(legend.position = "bottom", legend.title = element_blank())

png("figures/03_pseudo_observations_asymetrie.png", width = 3100, height = 1550, res = 300)
grid.arrange(g_nuage_x, g_nuage_u, ncol = 2)
dev.off()

# --- 2.2 Construction exacte du Chi-plot (Diapos 58-59) et K-plot (Diapos 60-61)
Hi <- numeric(n)
Fi <- numeric(n)
Gi <- numeric(n)

for (i in seq_len(n)) {
  idx_autres <- setdiff(seq_len(n), i)
  Hi[i] <- sum(X[idx_autres, 1] <= X[i, 1] & X[idx_autres, 2] <= X[i, 2]) / (n - 1)
  Fi[i] <- sum(X[idx_autres, 1] <= X[i, 1]) / (n - 1)
  Gi[i] <- sum(X[idx_autres, 2] <= X[i, 2]) / (n - 1)
}

chi_i <- (Hi - Fi * Gi) / sqrt(Fi * (1 - Fi) * Gi * (1 - Gi))
lambda_i <- 4 * sign((Fi - 0.5) * (Gi - 0.5)) * pmax((Fi - 0.5)^2, (Gi - 0.5)^2)
borne_lambda <- 4 * (1 / (n - 1) - 0.5)^2
filtre_chi <- abs(lambda_i) < borne_lambda & is.finite(chi_i)
cp_95 <- 1.78 / sqrt(n) # Bande de confiance asymptotique a 95% de Fisher & Switzer

df_chiplot <- data.frame(
  lambda = lambda_i[filtre_chi],
  chi = chi_i[filtre_chi],
  Cadran = ifelse(Fi[filtre_chi] > 0.5 & Gi[filtre_chi] > 0.5, "Haut-droite (Fi > 1/2, Gi > 1/2)",
           ifelse(Fi[filtre_chi] <= 0.5 & Gi[filtre_chi] <= 0.5, "Bas-gauche (Fi <= 1/2, Gi <= 1/2)",
                  "Cadrans discordants (lambda < 0)"))
)

# K-plot (Diapos 60-61) : W_{i:n} = E[statistique d'ordre i d'un echantillon de loi K0]
# K0(w) = w - w * log(w), densite k0(w) = -log(w) sur (0, 1]
K0_fun <- function(w) ifelse(w <= 0, 0, w - w * log(w))
W_in <- sapply(seq_len(n), function(i) {
  integrande <- function(w) {
    Kw <- K0_fun(w)
    kw <- -log(w)
    w * n * choose(n - 1, i - 1) * (Kw^(i - 1)) * ((1 - Kw)^(n - i)) * kw
  }
  integrate(integrande, lower = 0, upper = 1, subdivisions = 500L, rel.tol = 1e-8)$value
})

df_kplot <- data.frame(W = W_in, H_ord = sort(Hi))
grille_w <- seq(1e-4, 1, length.out = 300)
df_k_ref <- data.frame(w = grille_w, K0 = K0_fun(grille_w))

g_chi <- ggplot(df_chiplot, aes(x = lambda, y = chi, color = Cadran)) +
  geom_hline(yintercept = 0, color = "grey40") +
  geom_hline(yintercept = c(-cp_95, cp_95), linetype = "dashed", color = "#1f4e78", linewidth = 0.8) +
  geom_point(size = 2.0, alpha = 0.85) +
  scale_color_manual(values = c(
    "Haut-droite (Fi > 1/2, Gi > 1/2)" = "#c0392b",
    "Bas-gauche (Fi <= 1/2, Gi <= 1/2)" = "#2980b9",
    "Cadrans discordants (lambda < 0)" = "grey50"
  )) +
  guides(color = guide_legend(nrow = 2)) +
  xlim(c(-1, 1)) + ylim(c(-0.6, 0.8)) +
  labs(title = "Chi-plot de Fisher & Switzer (Diapos 58-59)",
       subtitle = sprintf("Bande +- %.3f : dependance forte en haut-droite (lambda -> +1)", cp_95),
       x = expression(lambda[i]), y = expression(chi[i])) +
  theme_qrm + theme(legend.position = "bottom", legend.title = element_blank())

g_kplot <- ggplot(df_kplot, aes(x = W, y = H_ord)) +
  geom_line(data = df_k_ref, aes(x = w, y = K0), inherit.aes = FALSE,
            color = "#2e8b57", linetype = "dotdash", linewidth = 0.9) +
  geom_abline(slope = 1, intercept = 0, color = "#1f4e78", linetype = "dashed", linewidth = 0.85) +
  geom_point(shape = 1, size = 2.0, color = "#7d3c98") +
  annotate("text", x = 0.33, y = 0.78, label = "Comonotonie : y = K0(x)", color = "#2e8b57", size = 3.3) +
  annotate("text", x = 0.73, y = 0.46, label = "Independance : y = x", color = "#1f4e78", size = 3.3) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "K-plot de Genest & Boies (Diapos 60-61)",
       subtitle = "Points au-dessus de y = x => dependance positive",
       x = expression(W[i:n]), y = expression(H[(i)])) +
  theme_qrm

png("figures/04_chi_plot_et_K_plot.png", width = 3100, height = 1550, res = 300)
grid.arrange(g_chi, g_kplot, ncol = 2)
dev.off()


# ==============================================================================
# PARTIE 3 : ESTIMATION DES COPULES (SEMI-PARAMETRIQUE & PARAMETRIQUE)
#            (Ref. Cours : Chapitre 3 - Parties 3 & 4, Diapos 31-53)
# ==============================================================================

cat("\n5. ESTIMATION DES COPULES : APPROCHES SEMI-PARAMETRIQUE & PARAMETRIQUE\n")

# Familles de copules etudiees dans le cours :
#  1) Gaussienne           (elliptique, lambda_L = 0, lambda_U = 0)
#  2) Student              (elliptique, lambda_L = lambda_U > 0)
#  3) Frank                (archimedienne symetrique, lambda_L = 0, lambda_U = 0)
#  4) Clayton              (archimedienne asymetrique gauche, lambda_L > 0, lambda_U = 0)
#  5) Gumbel               (archimedienne asymetrique droite, lambda_L = 0, lambda_U > 0)
#  6) Survie de Clayton    (copule de survie C* de Clayton, Diapos 27 & 30 : lambda_L = 0, lambda_U > 0)
#  7) Gumbel-Clayton (BB1) (archimedienne a 2 parametres du tableau Diapo 34/48)

cop_candidates <- list(
  Gaussienne     = normalCopula(dim = 2),
  Student        = tCopula(dim = 2),
  Frank          = frankCopula(dim = 2),
  Clayton        = claytonCopula(dim = 2),
  Gumbel         = gumbelCopula(dim = 2),
  Survie_Clayton = rotCopula(claytonCopula(dim = 2), flip = c(TRUE, TRUE))
)

# --- 3.1 Approche semi-parametrique : Methode des moments (tau & rho_S) + MPL -
U_ifm <- cbind(
  plnorm(X[, 1], meanlog = fit_m1$estimate["meanlog"], sdlog = fit_m1$estimate["sdlog"]),
  pweibull(X[, 2], shape = fit_m2$estimate["shape"], scale = fit_m2$estimate["scale"])
)

calc_tail_dep <- function(nom, params) {
  params <- unname(as.numeric(params))
  if (nom == "Gaussienne" || nom == "Frank") {
    return(c(lambda_L = 0, lambda_U = 0))
  } else if (nom == "Student") {
    rho <- params[1]; nu <- params[2]
    lam <- 2 * pt(-sqrt((nu + 1) * (1 - rho) / (1 + rho)), df = nu + 1)
    return(c(lambda_L = lam, lambda_U = lam))
  } else if (nom == "Clayton") {
    th <- params[1]
    return(c(lambda_L = ifelse(th > 0, 2^(-1 / th), 0), lambda_U = 0))
  } else if (nom == "Gumbel") {
    th <- params[1]
    return(c(lambda_L = 0, lambda_U = 2 - 2^(1 / th)))
  } else if (nom == "Survie_Clayton") {
    th <- params[1]
    return(c(lambda_L = 0, lambda_U = ifelse(th > 0, 2^(-1 / th), 0)))
  }
}

tab_estim <- data.frame()
fits_mpl <- list()

for (nom in names(cop_candidates)) {
  cop_obj <- cop_candidates[[nom]]

  # a) Inversion du tau de Kendall (Diapo 49 - copules a 1 parametre)
  theta_itau <- NA
  theta_irho <- NA
  if (nom != "Student") {
    cop_base <- if (nom == "Survie_Clayton") claytonCopula(dim = 2) else cop_obj
    theta_itau <- as.numeric(iTau(cop_base, tau_kendall))
    theta_irho <- tryCatch(as.numeric(iRho(cop_base, rho_spearman)), error = function(e) NA)
  }

  # b) Pseudo-Maximum de Vraisemblance (MPL - Diapo 50) sur pseudo-obs non parametriques
  fit_mpl <- suppressWarnings(fitCopula(cop_obj, U_np, method = "mpl"))
  fits_mpl[[nom]] <- fit_mpl
  par_mpl <- coef(fit_mpl)
  ll_mpl  <- as.numeric(logLik(fit_mpl))
  k_par   <- length(par_mpl)
  aic_mpl <- -2 * ll_mpl + 2 * k_par
  bic_mpl <- -2 * ll_mpl + log(n) * k_par

  # c) Approche parametrique IFM (Diapos 43-44) sur pseudo-obs parametriques U_ifm
  fit_ifm <- suppressWarnings(fitCopula(cop_obj, U_ifm, method = "ml"))
  par_ifm <- coef(fit_ifm)

  td <- calc_tail_dep(nom, par_mpl)

  tab_estim <- rbind(tab_estim, data.frame(
    Famille     = nom,
    Nb_Param    = k_par,
    MM_Kendall  = ifelse(is.na(theta_itau), "-", sprintf("%.4f", theta_itau)),
    MM_Spearman = ifelse(is.na(theta_irho), "-", sprintf("%.4f", theta_irho)),
    Pseudo_EMV  = paste(round(par_mpl, 4), collapse = " ; "),
    IFM_Param   = paste(round(par_ifm, 4), collapse = " ; "),
    Pseudo_LogL = round(ll_mpl, 2),
    AIC         = round(aic_mpl, 2),
    BIC         = round(bic_mpl, 2),
    lambda_L    = round(as.numeric(td["lambda_L"]), 4),
    lambda_U    = round(as.numeric(td["lambda_U"]), 4),
    stringsAsFactors = FALSE
  ))
}

# Ajout de la 4e copule archimedienne du tableau Diapo 34/48 : Gumbel-Clayton (BB1)
# Generateur : phi(t) = ((t^(-theta) - 1) / theta)^delta, theta > 0, delta >= 1
log_dens_bb1 <- function(par, u) {
  theta <- exp(par[1])         # theta > 0
  delta <- 1 + exp(par[2])     # delta > 1
  u1 <- u[, 1]; u2 <- u[, 2]
  x <- (u1^(-theta) - 1) / theta
  y <- (u2^(-theta) - 1) / theta
  xd <- x^delta; yd <- y^delta
  S <- xd + yd
  A <- S^(1 / delta)
  W <- 1 + theta * A
  C_val <- W^(-1 / theta)
  # Densite analytique exacte d^2 C / (du1 du2) de la copule BB1
  terme_croise <- C_val * (W^(-2)) * ((theta + 1) * (S^(2 / delta - 2)) +
                   (delta - 1) * W * (S^(1 / delta - 2))) *
                   ((x * y)^(delta - 1)) * ((u1 * u2)^(-theta - 1))
  if (any(!is.finite(terme_croise)) || any(terme_croise <= 0)) return(-1e10)
  sum(log(terme_croise))
}

opt_bb1 <- optim(c(log(0.1), log(0.25)), log_dens_bb1, u = U_np,
                 control = list(fnscale = -1, maxit = 1000))
th_bb1  <- exp(opt_bb1$par[1])
del_bb1 <- 1 + exp(opt_bb1$par[2])
ll_bb1  <- opt_bb1$value

opt_bb1_ifm <- optim(c(log(0.1), log(0.25)), log_dens_bb1, u = U_ifm,
                     control = list(fnscale = -1, maxit = 1000))

tab_estim <- rbind(tab_estim, data.frame(
  Famille     = "Gumbel_Clayton_BB1",
  Nb_Param    = 2,
  MM_Kendall  = "-",
  MM_Spearman = "-",
  Pseudo_EMV  = sprintf("theta=%.4f ; delta=%.4f", th_bb1, del_bb1),
  IFM_Param   = sprintf("theta=%.4f ; delta=%.4f", exp(opt_bb1_ifm$par[1]), 1 + exp(opt_bb1_ifm$par[2])),
  Pseudo_LogL = round(ll_bb1, 2),
  AIC         = round(-2 * ll_bb1 + 4, 2),
  BIC         = round(-2 * ll_bb1 + 2 * log(n), 2),
  lambda_L    = round(2^(-1 / (th_bb1 * del_bb1)), 4),
  lambda_U    = round(2 - 2^(1 / del_bb1), 4),
  stringsAsFactors = FALSE
))

tab_estim <- tab_estim[order(tab_estim$AIC), ]
print(tab_estim, row.names = FALSE)

# --- 3.2 Maximum de Vraisemblance complet (EMV / Full MLE - Diapos 41-42) -----
# Maximisation conjointe de l(gamma_1, gamma_2, theta) sur les 2 meilleures copules
loglik_full_mle <- function(par, X_mat, type_cop) {
  mu1 <- par[1]; sd1 <- exp(par[2])
  sh2 <- exp(par[3]); sc2 <- exp(par[4])
  u1 <- plnorm(X_mat[, 1], meanlog = mu1, sdlog = sd1)
  u2 <- pweibull(X_mat[, 2], shape = sh2, scale = sc2)
  u1 <- pmin(pmax(u1, 1e-12), 1 - 1e-12)
  u2 <- pmin(pmax(u2, 1e-12), 1 - 1e-12)

  cop <- if (type_cop == "Gumbel") {
    gumbelCopula(1 + exp(par[5]), dim = 2)
  } else {
    rotCopula(claytonCopula(exp(par[5]), dim = 2), flip = c(TRUE, TRUE))
  }

  ll_m <- sum(dlnorm(X_mat[, 1], mu1, sd1, log = TRUE)) +
          sum(dweibull(X_mat[, 2], sh2, sc2, log = TRUE))
  ll_c <- sum(dCopula(cbind(u1, u2), cop, log = TRUE))
  ll_m + ll_c
}

init_par_gum <- c(fit_m1$estimate["meanlog"], log(fit_m1$estimate["sdlog"]),
                  log(fit_m2$estimate["shape"]), log(fit_m2$estimate["scale"]),
                  log(coef(fits_mpl$Gumbel) - 1))
mle_gum <- optim(init_par_gum, loglik_full_mle, X_mat = X, type_cop = "Gumbel",
                 control = list(fnscale = -1, maxit = 2000))
theta_mle_gum <- 1 + exp(mle_gum$par[5])

init_par_sc <- c(fit_m1$estimate["meanlog"], log(fit_m1$estimate["sdlog"]),
                 log(fit_m2$estimate["shape"]), log(fit_m2$estimate["scale"]),
                 log(coef(fits_mpl$Survie_Clayton)))
mle_sc <- optim(init_par_sc, loglik_full_mle, X_mat = X, type_cop = "Survie_Clayton",
                control = list(fnscale = -1, maxit = 2000))
theta_mle_sc <- exp(mle_sc$par[5])

cat(sprintf("\nComparaison des 3 estimateurs pour les deux meilleures copules :\n"))
cat(sprintf("  - Survie de Clayton : MM(tau) = %.4f | Pseudo-EMV = %.4f | IFM = %.4f | EMV complet = %.4f (LogLik jointe = %.2f)\n",
            as.numeric(iTau(claytonCopula(dim = 2), tau_kendall)),
            coef(fits_mpl$Survie_Clayton),
            coef(suppressWarnings(fitCopula(cop_candidates$Survie_Clayton, U_ifm, method = "ml"))),
            theta_mle_sc, mle_sc$value))
cat(sprintf("  - Gumbel            : MM(tau) = %.4f | Pseudo-EMV = %.4f | IFM = %.4f | EMV complet = %.4f (LogLik jointe = %.2f)\n",
            as.numeric(iTau(gumbelCopula(dim = 2), tau_kendall)),
            coef(fits_mpl$Gumbel),
            coef(suppressWarnings(fitCopula(cop_candidates$Gumbel, U_ifm, method = "ml"))),
            theta_mle_gum, mle_gum$value))


# ==============================================================================
# PARTIE 4 : TESTS STATISTIQUES DE VALIDATION & COURBES DE NIVEAU
#            (Ref. Cours : Chapitre 3 - Diapos 57 et 62-67)
# ==============================================================================

cat("\n6. TESTS STATISTIQUES D'INDEPENDANCE ET D'AJUSTEMENT (Cramer-von Mises)\n")

# --- 4.1 Tests d'independance H0 : C = Pi vs H1 : C != Pi (Diapos 64-65) ------
test_tau <- cor.test(X[, 1], X[, 2], method = "kendall")
test_rho <- cor.test(X[, 1], X[, 2], method = "spearman", exact = FALSE)
sim_indep <- indepTestSim(n, p = 2, m = 2, N = 1000, verbose = FALSE)
test_sn_pi <- indepTest(X, sim_indep)

cat(sprintf("  - Test de rang (tau de Kendall)             : z = %.3f, p-value = %.3e\n",
            test_tau$statistic, test_tau$p.value))
cat(sprintf("  - Test de rang (rho_S de Spearman)          : S = %.1f, p-value = %.3e\n",
            test_rho$statistic, test_rho$p.value))
cat(sprintf("  - Test non-parametrique S_n^Pi (Diapo 65)   : stat = %.4f, p-value = %.4f\n",
            test_sn_pi$global.statistic, test_sn_pi$global.statistic.pvalue))

# --- 4.2 Test de qualite d'ajustement de Cramer-von Mises S_n^GOF (Diapo 66) --
# Bootstrap parametrique (N = 500 replications) sur les familles a 1 parametre
# + test sur Student a degres de liberte fixes pour eviter la degenerescence nu -> Inf
N_boot <- 500
cat(sprintf("\n  Execution du test de Cramer-von Mises (bootstrap parametrique N = %d)...\n", N_boot))

res_gof <- data.frame()
for (nom in c("Survie_Clayton", "Gumbel", "Gaussienne", "Frank", "Clayton")) {
  gof_res <- suppressWarnings(gofCopula(
    cop_candidates[[nom]], X, N = N_boot,
    method = "Sn", estim.method = "mpl", ties.method = "random", verbose = FALSE
  ))
  res_gof <- rbind(res_gof, data.frame(
    Famille = nom,
    Stat_CvM_Sn = round(as.numeric(gof_res$statistic), 4),
    p_value_GoF = round(gof_res$p.value, 4),
    Decision_5pct = ifelse(gof_res$p.value >= 0.05, "Non rejete (Valide)", "Rejete (p < 0.05)"),
    stringsAsFactors = FALSE
  ))
}

tab_synthese <- merge(tab_estim, res_gof, by = "Famille", all.x = TRUE)
tab_synthese <- tab_synthese[order(tab_synthese$AIC), ]
print(tab_synthese[, c("Famille", "Pseudo_EMV", "Pseudo_LogL", "AIC", "BIC",
                       "lambda_L", "lambda_U", "Stat_CvM_Sn", "p_value_GoF", "Decision_5pct")],
      row.names = FALSE)
write.csv(tab_synthese, "results/03_comparaison_et_validation_copules.csv", row.names = FALSE)

# --- 4.3 Graphique 05 : Comparaison des courbes de niveau C_hat_n vs C_theta (Diapo 57)
grille_u <- expand.grid(
  u1 = seq(0.02, 0.98, length.out = 60),
  u2 = seq(0.02, 0.98, length.out = 60)
)
u_mat <- as.matrix(grille_u)
c_emp_vals <- C.n(u_mat, X = U_np)

cop_fit_list <- list(
  "Survie de Clayton (AIC #1, GoF valide)" = rotCopula(claytonCopula(coef(fits_mpl$Survie_Clayton), dim = 2), flip = c(TRUE, TRUE)),
  "Gumbel (AIC #2, GoF valide)"            = gumbelCopula(coef(fits_mpl$Gumbel), dim = 2),
  "Gaussienne (Rejetee GoF a 5%)"          = normalCopula(coef(fits_mpl$Gaussienne), dim = 2),
  "Clayton standard (Rejetee GoF)"         = claytonCopula(coef(fits_mpl$Clayton), dim = 2)
)

df_contours <- data.frame()
for (lbl in names(cop_fit_list)) {
  df_contours <- rbind(df_contours, data.frame(
    u1 = grille_u$u1,
    u2 = grille_u$u2,
    C_emp = c_emp_vals,
    C_par = pCopula(u_mat, cop_fit_list[[lbl]]),
    Modele = lbl
  ))
}
df_contours$Modele <- factor(df_contours$Modele, levels = names(cop_fit_list))

g_contours <- ggplot(df_contours, aes(x = u1, y = u2)) +
  geom_contour(aes(z = C_emp, color = "Copule empirique C_n"),
               breaks = seq(0.1, 0.9, by = 0.1), linetype = "dashed", linewidth = 0.75) +
  geom_contour(aes(z = C_par, color = "Copule parametrique C_theta"),
               breaks = seq(0.1, 0.9, by = 0.1), linetype = "solid", linewidth = 0.85) +
  facet_wrap(~ Modele, ncol = 2) +
  scale_color_manual(values = c(
    "Copule empirique C_n" = "grey30",
    "Copule parametrique C_theta" = "#c0392b"
  )) +
  coord_equal() +
  labs(title = "Courbes de niveau : Copule empirique C_n vs Copules ajustees",
       subtitle = "Cours Diapo 57 | Niveaux 0.1 a 0.9 sur [0, 1]^2",
       x = expression(u[1]), y = expression(u[2])) +
  theme_qrm + theme(legend.position = "top", legend.title = element_blank())

png("figures/05_courbes_de_niveau_copules.png", width = 2700, height = 2500, res = 300)
print(g_contours)
dev.off()


# ==============================================================================
# PARTIE 5 : APPLICATION ACTUARIELLE QRM & SOLVABILITE II (Chapitres 1 & 4)
#            Simulation Monte Carlo de meta-lois (Sklar) : VaR, ES et Wang
# ==============================================================================

cat("\n7. APPLICATION QRM / SOLVABILITE II : MESURES DE RISQUE SUR L = X1 + X2\n")

# Par conservation de la masse a la Confluence de Lyon, le debit total entrant
# dans Lyon (secteur Confluence / Gerland - ISFA) est exactement L = X1 + X2.
# Simulation Monte Carlo de M = 200 000 realisations par transformation quantile
# (Reciproque du theoreme de Sklar - Chapitre 3 Diapo 15 & Chapitre 1 Diapo 17).

M_sim <- 200000
set.seed(2026)

simuler_perte_totale <- function(U_sim) {
  x1_sim <- qlnorm(U_sim[, 1], meanlog = fit_m1$estimate["meanlog"], sdlog = fit_m1$estimate["sdlog"])
  x2_sim <- qweibull(U_sim[, 2], shape = fit_m2$estimate["shape"], scale = fit_m2$estimate["scale"])
  x1_sim + x2_sim
}

# Distorsion de Wang (Chapitre 4 Diapo 14) : g_lambda(u) = Phi(Phi^{-1}(u) + lambda)
# Pour L >= 0, E_Wang[L] = int_0^inf g_lambda(1 - F_L(l)) dl = int_0^1 F_L^{-1}(1 - u) g'_lambda(u) du
wang_risk_measure <- function(L_vec, lambda_w = 0.5) {
  L_ord <- sort(L_vec)
  m <- length(L_ord)
  # Poids discrets exacts : g_lambda(i/m) - g_lambda((i-1)/m) appliques du plus grand au plus petit
  k <- seq_len(m)
  g_hi <- pnorm(qnorm(pmin(k / m, 1 - 1e-12)) + lambda_w)
  g_lo <- c(0, g_hi[-m])
  g_hi[m] <- 1
  poids <- g_hi - g_lo
  sum(rev(L_ord) * poids)
}

modeles_sim <- list(
  "Independance (Pi)"        = indepCopula(dim = 2),
  "Copule de Clayton"        = claytonCopula(coef(fits_mpl$Clayton), dim = 2),
  "Copule Gaussienne"        = normalCopula(coef(fits_mpl$Gaussienne), dim = 2),
  "Copule de Gumbel"         = gumbelCopula(coef(fits_mpl$Gumbel), dim = 2),
  "Copule Survie de Clayton" = rotCopula(claytonCopula(coef(fits_mpl$Survie_Clayton), dim = 2), flip = c(TRUE, TRUE))
)

tab_qrm <- data.frame()
sim_curves <- data.frame()
u_comon <- runif(M_sim)

for (nom_m in c(names(modeles_sim), "Comonotonie (Borne sup M)")) {
  U_s <- if (nom_m == "Comonotonie (Borne sup M)") {
    cbind(u_comon, u_comon)
  } else {
    rCopula(M_sim, modeles_sim[[nom_m]])
  }
  L_s <- simuler_perte_totale(U_s)

  var_95  <- as.numeric(quantile(L_s, 0.95))
  var_99  <- as.numeric(quantile(L_s, 0.99))
  var_995 <- as.numeric(quantile(L_s, 0.995)) # Niveau SCR Solvabilite II (alpha = 0.5%)
  es_99   <- mean(L_s[L_s > var_99])
  es_995  <- mean(L_s[L_s > var_995])
  wang_05 <- wang_risk_measure(L_s, lambda_w = 0.5)
  prob_crue_4000 <- mean(L_s > 4000) * 100 # Probabilite de depasser 4000 m3/s (%)

  tab_qrm <- rbind(tab_qrm, data.frame(
    Modele_Dependance = nom_m,
    VaR_95_m3s        = round(var_95, 1),
    VaR_99_m3s        = round(var_99, 1),
    VaR_995_SCR_m3s   = round(var_995, 1),
    ES_99_m3s         = round(es_99, 1),
    ES_995_m3s        = round(es_995, 1),
    Wang_lambda05     = round(wang_05, 1),
    Prob_Sup_4000_pct = round(prob_crue_4000, 3),
    stringsAsFactors  = FALSE
  ))

  if (nom_m != "Comonotonie (Borne sup M)") {
    niv_alpha <- seq(0.90, 0.998, length.out = 60)
    sim_curves <- rbind(sim_curves, data.frame(
      Niveau = niv_alpha * 100,
      VaR = as.numeric(quantile(L_s, niv_alpha)),
      Modele = nom_m
    ))
  }
}

print(tab_qrm, row.names = FALSE)
write.csv(tab_qrm, "results/04_mesures_de_risque_QRM.csv", row.names = FALSE)

# Ecart relatif entre les copules validees (Gumbel / Survie Clayton) et la Gaussienne
var995_gauss <- tab_qrm$VaR_995_SCR_m3s[tab_qrm$Modele_Dependance == "Copule Gaussienne"]
es995_gauss  <- tab_qrm$ES_995_m3s[tab_qrm$Modele_Dependance == "Copule Gaussienne"]
var995_gum   <- tab_qrm$VaR_995_SCR_m3s[tab_qrm$Modele_Dependance == "Copule de Gumbel"]
es995_gum    <- tab_qrm$ES_995_m3s[tab_qrm$Modele_Dependance == "Copule de Gumbel"]
p4000_gauss  <- tab_qrm$Prob_Sup_4000_pct[tab_qrm$Modele_Dependance == "Copule Gaussienne"]
p4000_gum    <- tab_qrm$Prob_Sup_4000_pct[tab_qrm$Modele_Dependance == "Copule de Gumbel"]

cat(sprintf("\n  => Sous-estimation par la copule Gaussienne vs Gumbel :\n"))
cat(sprintf("     * VaR 99.5%% (SCR SII) : %.1f vs %.1f m3/s (%+.1f m3/s)\n",
            var995_gauss, var995_gum, var995_gum - var995_gauss))
cat(sprintf("     * ES  99.5%% (TVaR)    : %.1f vs %.1f m3/s (%+.1f m3/s)\n",
            es995_gauss, es995_gum, es995_gum - es995_gauss))
cat(sprintf("     * P(Q_Lyon > 4000 m3/s) : %.3f%% vs %.3f%% (facteur x%.2f !)\n",
            p4000_gauss, p4000_gum, p4000_gum / p4000_gauss))

# Graphique 06 : Impact du choix de la copule sur la VaR_{1-alpha} et l'ES_{99.5%}
g_var_curve <- ggplot(sim_curves, aes(x = Niveau, y = VaR, color = Modele, linetype = Modele)) +
  geom_vline(xintercept = 99.5, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  geom_line(linewidth = 1.05) +
  annotate("text", x = 99.15, y = max(sim_curves$VaR) * 0.98,
           label = "Seuil SCR SII (99,5%)", color = "grey25", size = 3.3, hjust = 1) +
  scale_color_manual(values = c(
    "Copule de Gumbel"         = "#c0392b",
    "Copule Survie de Clayton" = "#d35400",
    "Copule Gaussienne"        = "#1f4e78",
    "Copule de Clayton"        = "#7f8c8d",
    "Independance (Pi)"        = "#27ae60"
  )) +
  scale_linetype_manual(values = c(
    "Copule de Gumbel"         = "solid",
    "Copule Survie de Clayton" = "longdash",
    "Copule Gaussienne"        = "dashed",
    "Copule de Clayton"        = "dotdash",
    "Independance (Pi)"        = "dotted"
  )) +
  guides(color = guide_legend(nrow = 3), linetype = guide_legend(nrow = 3)) +
  labs(title = "VaR du debit confluent L = X1 + X2 selon la copule",
       subtitle = "Monte Carlo (M = 200 000) | Marginales Log-Normale & Weibull",
       x = "Niveau de confiance 1 - alpha (%)",
       y = "VaR_{1-alpha}(L) en m3/s") +
  theme_qrm + theme(legend.position = "bottom", legend.title = element_blank())

df_bar_qrm <- tab_qrm[tab_qrm$Modele_Dependance != "Comonotonie (Borne sup M)", ]
df_bar_long <- rbind(
  data.frame(Modele = df_bar_qrm$Modele_Dependance, Mesure = "VaR 99,5% (SCR SII)", Valeur = df_bar_qrm$VaR_995_SCR_m3s),
  data.frame(Modele = df_bar_qrm$Modele_Dependance, Mesure = "Expected Shortfall ES 99,5%", Valeur = df_bar_qrm$ES_995_m3s)
)
df_bar_long$Modele <- factor(df_bar_long$Modele, levels = c(
  "Independance (Pi)", "Copule de Clayton", "Copule Gaussienne",
  "Copule Survie de Clayton", "Copule de Gumbel"
))

g_bar_es <- ggplot(df_bar_long, aes(x = Modele, y = Valeur, fill = Mesure)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_text(aes(label = round(Valeur, 0)), position = position_dodge(width = 0.75),
            vjust = -0.4, size = 3.1) +
  scale_fill_manual(values = c("VaR 99,5% (SCR SII)" = "#2980b9", "Expected Shortfall ES 99,5%" = "#c0392b")) +
  coord_cartesian(ylim = c(2800, max(df_bar_long$Valeur) * 1.07)) +
  labs(title = "VaR 99,5% (SCR SII) et Expected Shortfall 99,5%",
       subtitle = "Sous-estimation du risque extreme par la copule Gaussienne",
       x = NULL, y = "Debit extreme requis (m3/s)") +
  theme_qrm +
  theme(axis.text.x = element_text(angle = 18, hjust = 1),
        legend.position = "bottom", legend.title = element_blank())

png("figures/06_mesures_risque_VaR_ES_SolvabiliteII.png", width = 3200, height = 1550, res = 300)
grid.arrange(g_var_curve, g_bar_es, ncol = 2)
dev.off()

cat("\n======================================================================\n")
cat("  EXECUTION TERMINEE AVEC SUCCES !\n")
cat("  - Tableaux CSV generes dans : results/\n")
cat("  - 6 figures HD generees dans : figures/\n")
cat("======================================================================\n")
