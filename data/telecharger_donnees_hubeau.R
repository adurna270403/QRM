# ==============================================================================
# Script annexe : Extraction reproductible des donnees officielles Hub'Eau
# Projet Quantitative Risk Management (QRM) - Master 2 Actuariat - ISFA Lyon 1
#
# Source officielle (Open Data - Licence Ouverte Etalab 2.0) :
#   Plateforme Hub'Eau / HydroPortail (Eaufrance - Ministere de la Transition
#   Ecologique) : https://hubeau.eaufrance.fr/page/api-hydrometrie
#
# Stations hydrometriques en amont immediat de la Confluence de Lyon :
#   - V163002001 : Le Rhone a Lagnieu (CNR)       - regime nivo-glaciaire alpin
#   - U430001001 : La Saone a Macon [amont]       - regime pluvial oceanique
# Grandeur : QmnJ (Debit moyen journalier valide, converti de L/s en m^3/s)
# ==============================================================================

telecharger_serie_hubeau <- function(code_station, date_debut, date_fin) {
  url <- paste0(
    "https://hubeau.eaufrance.fr/api/v2/hydrometrie/obs_elab?",
    "code_entite=", code_station,
    "&grandeur_hydro_elab=QmnJ",
    "&date_debut_obs_elab=", date_debut,
    "&date_fin_obs_elab=", date_fin,
    "&size=20000&format=csv"
  )
  df <- read.csv2(url, stringsAsFactors = FALSE)
  df$resultat_obs_elab <- as.numeric(df$resultat_obs_elab)
  df <- df[!is.na(df$resultat_obs_elab), c("date_obs_elab", "resultat_obs_elab")]
  df$Q_m3s <- df$resultat_obs_elab / 1000.0
  df[, c("date_obs_elab", "Q_m3s")]
}

# Note : Le fichier nettoyé 'data/crues_confluence_lyon.csv' est deja fourni
# avec le projet pour une execution hors-ligne immediate. Ce script permet de
# regenerer le fichier a l'identique depuis l'API publique Hub'Eau si souhaite.
if (sys.nframe() == 0) {
  cat("Telechargement des chroniques journalieres depuis Hub'Eau (Eaufrance)...\n")
  rhone <- telecharger_serie_hubeau("V163002001", "1987-01-01", "2025-12-31")
  saone1 <- telecharger_serie_hubeau("U430001001", "1987-01-01", "2005-12-31")
  saone2 <- telecharger_serie_hubeau("U430001001", "2006-01-01", "2025-12-31")
  saone <- unique(rbind(saone1, saone2))

  colnames(rhone) <- c("date", "Q_Rhone_m3s")
  colnames(saone) <- c("date", "Q_Saone_m3s")

  df_jour <- merge(rhone, saone, by = "date")
  df_jour <- df_jour[order(df_jour$date), ]
  df_jour$Q_Confluence_Lyon_m3s <- df_jour$Q_Rhone_m3s + df_jour$Q_Saone_m3s

  # Declustering hydrologique : pics locaux sur fenetre glissante de +- 25 jours
  # afin de garantir l'independance meteorologique entre episodes successifs
  W <- 25
  n_j <- nrow(df_jour)
  qtot <- df_jour$Q_Confluence_Lyon_m3s
  idx_pics <- integer(0)

  for (i in (W + 1):(n_j - W)) {
    fenetre <- qtot[(i - W):(i + W)]
    if (qtot[i] == max(fenetre) && all(qtot[i] > qtot[(i - W):(i - 1)])) {
      idx_pics <- c(idx_pics, i)
    }
  }

  episodes <- df_jour[idx_pics, ]
  episodes$id_episode <- seq_len(nrow(episodes))
  episodes$date_pic <- episodes$date
  episodes$annee <- as.integer(substr(episodes$date_pic, 1, 4))
  episodes$mois <- as.integer(substr(episodes$date_pic, 6, 7))
  episodes$Q_Rhone_m3s <- round(episodes$Q_Rhone_m3s, 2)
  episodes$Q_Saone_m3s <- round(episodes$Q_Saone_m3s, 2)
  episodes$Q_Confluence_Lyon_m3s <- round(episodes$Q_Rhone_m3s + episodes$Q_Saone_m3s, 2)

  cols_out <- c(
    "id_episode", "date_pic", "annee", "mois",
    "Q_Rhone_m3s", "Q_Saone_m3s", "Q_Confluence_Lyon_m3s"
  )
  dir.create("data", showWarnings = FALSE, recursive = TRUE)
  write.csv(episodes[, cols_out], "data/crues_confluence_lyon.csv", row.names = FALSE)
  cat(sprintf("Extraction terminee : %d episodes enregistres dans data/crues_confluence_lyon.csv\n", nrow(episodes)))
}
