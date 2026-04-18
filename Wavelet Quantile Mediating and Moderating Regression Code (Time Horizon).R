## =====================================================================
## Wavelet quantile MODERATION + MEDIATION Regression (shared MRA)
## By Tomiwa Sunday Adebayo
## Journal Title: Statistical Journal of the IAOS
## DOI: 10.1177/18747655261445375
## Can ESGUncertainty Alter the Emissions Impact of Renewable Energy
## Consumption? Statistical Evidence from a Novel Wavelet Quantile
## Moderation–Mediation Regression
## X -> Z -> Y   (Mediation)
## Z moderates X -> Y via (X×Z)  (Moderation)
##
## OUTPUT (Bands: Short/Medium/Long):
##   - Direct (total):        Y ~ X
##   - Interaction:           Y ~ X + Z + XZ   (coef on XZ)
##   - Path a (mediation):    Z ~ X
##   - Path b (mediation):    Y ~ X + Z        (coef on Z)
##   - Indirect:              a*b (joint p = max(p_a, p_b))
##
## IMPORTANT:
##   - DETAILS ONLY (D1..DJ).
##   - Bands follow standard wavelet convention by levels:
##       Short  = D1–D2  -> [2–8]
##       Medium = D3–D4  -> [8–32]
##       Long   = D5–DJ  -> [32–2^(J+1)]
## =====================================================================

rm(list = ls(all = TRUE))

suppressPackageStartupMessages({
  library(readxl)
  library(waveslim)
  library(quantreg)
  library(lattice)
  library(parallel)
  library(writexl)
  library(gridExtra)
})

options(warn = -1)
options(mc.cores = detectCores())
set.seed(12345)

## ── USER SETTINGS (CHANGE ONLY THIS BLOCK) ──────────────────────────────────
data_file <- "DATAUSA.xlsx"
date_col  <- "Date"

dep_col   <- "TCO2"     # Y
main_col  <- "TREC"     # X
mod_col   <- "ESGUI"     # Z (mediator + moderator)

dep_label  <- "TCO2"
main_label <- "TREC"
mod_label  <- "ESGUI"

wf <- "la8"           # e.g., "la8", "la16"
data_freq <- "Monthly"  # "daily", "weekly", "monthly", "yearly" (label only)

save_png_bands <- FALSE

# For PNG export, choose what to save:
#   "direct"      -> Direct (Y~X)
#   "interaction" -> Interaction (XZ in Y~X+Z+XZ)
#   "a"           -> Path a (Z~X)
#   "b"           -> Path b (Z in Y~X+Z)
#   "indirect"    -> Indirect (a*b)
#   "all"         -> 5 plots in one PNG (stacked)
plot_mode_bands <- "all"

out_file <- paste0("WQR_ModMed_BANDS_",
                   main_col, "_", dep_col, "_", mod_col, ".xlsx")

tau <- c(0.01, 0.05, 0.10, 0.20, 0.30,
         0.40, 0.50, 0.60, 0.70, 0.80,
         0.90, 0.95, 0.99)

Rboot <- 100

## ── Load data ───────────────────────────────────────────────────────────────
Data <- read_excel(data_file)

if (!date_col %in% names(Data)) stop("date_col not found in the dataset.")
if (!dep_col  %in% names(Data)) stop("dep_col not found in the dataset.")
if (!main_col %in% names(Data)) stop("main_col not found in the dataset.")
if (!mod_col  %in% names(Data)) stop("mod_col not found in the dataset.")

Y <- as.numeric(Data[[dep_col]])
X <- as.numeric(Data[[main_col]])
Z <- as.numeric(Data[[mod_col]])

## ── SHARED Wavelet decomposition (MODWT–MRA) ────────────────────────────────
N  <- length(Y)
J <- floor(log2(N) - 3)

mra_list <- list(
  Y = mra(Y, wf = wf, J = J, method = "modwt", boundary = "periodic"),
  X = mra(X, wf = wf, J = J, method = "modwt", boundary = "periodic"),
  Z = mra(Z, wf = wf, J = J, method = "modwt", boundary = "periodic")
)

## DETAILS ONLY: D1..DJ
detail_names <- paste0("D", 1:J)

coeffs <- lapply(mra_list, function(m) {
  df <- as.data.frame(m[1:J])
  colnames(df) <- detail_names
  df
})

## ── Level / Band info (DETAILS ONLY; by-level convention) ───────────────────
lower  <- 2^(1:J)
upper  <- 2^(2:(J + 1))
Period <- paste0("[", lower, "-", upper, "]")

get_band_indices_by_levels <- function(J) {
  list(
    Short_idx  = intersect(1:2, 1:J),
    Medium_idx = intersect(3:4, 1:J),
    Long_idx   = intersect(5:J, 1:J)
  )
}

idxs <- get_band_indices_by_levels(J)
Short_idx  <- idxs$Short_idx
Medium_idx <- idxs$Medium_idx
Long_idx   <- idxs$Long_idx

## fallback if J is small
all_levels <- 1:J
if (length(Short_idx) == 0L) Short_idx <- 1L
if (length(Medium_idx) == 0L) {
  cand <- setdiff(all_levels, Short_idx)
  if (length(cand) > 0L) Medium_idx <- cand[1]
}
if (length(Long_idx) == 0L) {
  Long_idx <- setdiff(all_levels, union(Short_idx, Medium_idx))
  if (length(Long_idx) == 0L) Long_idx <- max(all_levels)
}

band_vec <- rep(NA_character_, J)
band_vec[Short_idx]  <- "Short"
band_vec[Medium_idx] <- "Medium"
band_vec[Long_idx]   <- "Long"

Band_Info <- data.frame(
  Level_Index = 1:J,
  Level_Name  = detail_names,
  Band        = band_vec,
  Period      = Period,
  stringsAsFactors = FALSE
)

cat("\n=== LEVEL / BAND SUMMARY (", data_freq, ", wf = ", wf, ") ===\n", sep = "")
print(Band_Info)

## ── Decomposition sheets for Excel (DETAILS ONLY) ───────────────────────────
decomp_dep  <- data.frame(Date = Data[[date_col]], coeffs$Y)
decomp_main <- data.frame(Date = Data[[date_col]], coeffs$X)
decomp_mod  <- data.frame(Date = Data[[date_col]], coeffs$Z)

sheets <- list()
sheets[[paste0(dep_col,  "_levels")]] <- decomp_dep
sheets[[paste0(main_col, "_levels")]] <- decomp_main
sheets[[paste0(mod_col,  "_levels")]] <- decomp_mod
sheets[["Band_Info"]]                 <- Band_Info

## ============================================================================
## BANDS (Short / Medium / Long) – MODERATION + MEDIATION
## ============================================================================

bands <- list(Short = Short_idx, Medium = Medium_idx, Long = Long_idx)

aggregate_band <- function(df, idx) rowSums(df[, idx, drop = FALSE])

build_band_data <- function(y_mat, x_mat, z_mat, idx) {
  y_band  <- aggregate_band(y_mat, idx)
  x_band  <- aggregate_band(x_mat, idx)
  z_band  <- aggregate_band(z_mat, idx)
  xz_band <- x_band * z_band
  tmp <- data.frame(y = y_band, x = x_band, z = z_band, xz = xz_band)
  tmp[complete.cases(tmp), ]
}

wave_data_band <- list(
  Short  = build_band_data(coeffs$Y, coeffs$X, coeffs$Z, bands$Short),
  Medium = build_band_data(coeffs$Y, coeffs$X, coeffs$Z, bands$Medium),
  Long   = build_band_data(coeffs$Y, coeffs$X, coeffs$Z, bands$Long)
)

## (1) Direct: Y ~ X
get_qr_stats_direct <- function(dat, taus, Rboot = 500) {
  dat_d <- dat[, c("y", "x")]
  dat_d <- dat_d[complete.cases(dat_d), ]
  out <- t(sapply(taus, function(t) {
    fit  <- rq(y ~ x, data = dat_d, tau = t)
    summ <- summary(fit, se = "boot", R = Rboot)
    b_x  <- summ$coefficients["x", "Value"]
    p_x  <- summ$coefficients["x", "Pr(>|t|)"]
    c(d_x = b_x, p_d = p_x)
  }))
  as.data.frame(out)
}

## (2) Interaction: Y ~ X + Z + XZ (coef on XZ)
get_qr_stats_interaction <- function(dat, taus, Rboot = 500) {
  dat_i <- dat[, c("y", "x", "z", "xz")]
  dat_i <- dat_i[complete.cases(dat_i), ]
  out <- t(sapply(taus, function(t) {
    fit  <- rq(y ~ x + z + xz, data = dat_i, tau = t)
    summ <- summary(fit, se = "boot", R = Rboot)
    b_xz <- summ$coefficients["xz", "Value"]
    p_xz <- summ$coefficients["xz", "Pr(>|t|)"]
    c(int_xz = b_xz, p_int = p_xz)
  }))
  as.data.frame(out)
}

## (3) Path a: Z ~ X
get_qr_stats_a <- function(dat, taus, Rboot = 500) {
  dat_a <- dat[, c("z", "x")]
  dat_a <- dat_a[complete.cases(dat_a), ]
  out <- t(sapply(taus, function(t) {
    fit  <- rq(z ~ x, data = dat_a, tau = t)
    summ <- summary(fit, se = "boot", R = Rboot)
    a_x  <- summ$coefficients["x", "Value"]
    p_a  <- summ$coefficients["x", "Pr(>|t|)"]
    c(a_x = a_x, p_a = p_a)
  }))
  as.data.frame(out)
}

## (4) Path b: Y ~ X + Z (coef on Z)
get_qr_stats_b <- function(dat, taus, Rboot = 500) {
  dat_b <- dat[, c("y", "x", "z")]
  dat_b <- dat_b[complete.cases(dat_b), ]
  out <- t(sapply(taus, function(t) {
    fit  <- rq(y ~ x + z, data = dat_b, tau = t)
    summ <- summary(fit, se = "boot", R = Rboot)
    b_z  <- summ$coefficients["z", "Value"]
    p_b  <- summ$coefficients["z", "Pr(>|t|)"]
    c(b_z = b_z, p_b = p_b)
  }))
  as.data.frame(out)
}

res_direct <- lapply(wave_data_band, get_qr_stats_direct,      taus = tau, Rboot = Rboot)
res_int    <- lapply(wave_data_band, get_qr_stats_interaction, taus = tau, Rboot = Rboot)
res_a      <- lapply(wave_data_band, get_qr_stats_a,           taus = tau, Rboot = Rboot)
res_b      <- lapply(wave_data_band, get_qr_stats_b,           taus = tau, Rboot = Rboot)

result_direct <- data.frame(
  Quantile = tau,
  Short  = res_direct$Short$d_x,
  Medium = res_direct$Medium$d_x,
  Long   = res_direct$Long$d_x,
  pS     = res_direct$Short$p_d,
  pM     = res_direct$Medium$p_d,
  pL     = res_direct$Long$p_d
)

result_interaction <- data.frame(
  Quantile = tau,
  Short  = res_int$Short$int_xz,
  Medium = res_int$Medium$int_xz,
  Long   = res_int$Long$int_xz,
  pS     = res_int$Short$p_int,
  pM     = res_int$Medium$p_int,
  pL     = res_int$Long$p_int
)

result_path_a <- data.frame(
  Quantile = tau,
  Short  = res_a$Short$a_x,
  Medium = res_a$Medium$a_x,
  Long   = res_a$Long$a_x,
  pS     = res_a$Short$p_a,
  pM     = res_a$Medium$p_a,
  pL     = res_a$Long$p_a
)

result_path_b <- data.frame(
  Quantile = tau,
  Short  = res_b$Short$b_z,
  Medium = res_b$Medium$b_z,
  Long   = res_b$Long$b_z,
  pS     = res_b$Short$p_b,
  pM     = res_b$Medium$p_b,
  pL     = res_b$Long$p_b
)

## Indirect: a*b + joint p = max(p_a, p_b)
indirect_band <- data.frame(
  Quantile = tau,
  Short  = result_path_a$Short  * result_path_b$Short,
  Medium = result_path_a$Medium * result_path_b$Medium,
  Long   = result_path_a$Long   * result_path_b$Long
)

beta_mat_ind <- as.matrix(indirect_band[, c("Short","Medium","Long")])
rownames(beta_mat_ind) <- sprintf("%.2f", tau)
colnames(beta_mat_ind) <- c("Short","Medium","Long")

sig_mat_ind <- matrix("", nrow = nrow(beta_mat_ind), ncol = ncol(beta_mat_ind),
                      dimnames = dimnames(beta_mat_ind))

pA <- result_path_a[, c("pS","pM","pL")]
pB <- result_path_b[, c("pS","pM","pL")]
colnames(pA) <- colnames(pB) <- c("Short","Medium","Long")

joint_p <- matrix(NA_real_, nrow = nrow(beta_mat_ind), ncol = ncol(beta_mat_ind),
                  dimnames = dimnames(beta_mat_ind))

for (i in seq_len(nrow(beta_mat_ind))) {
  for (j in seq_len(ncol(beta_mat_ind))) {
    pa <- pA[i, j]; pb <- pB[i, j]
    if (!is.na(pa) && !is.na(pb)) {
      pj <- max(pa, pb)
      joint_p[i, j] <- pj
      if (pj < 0.01)      sig_mat_ind[i, j] <- "***"
      else if (pj < 0.05) sig_mat_ind[i, j] <- "**"
      else if (pj < 0.10) sig_mat_ind[i, j] <- "*"
    }
  }
}

indirect_band$pS <- joint_p[, "Short"]
indirect_band$pM <- joint_p[, "Medium"]
indirect_band$pL <- joint_p[, "Long"]

## Helper: beta+sig matrices
make_beta_sig_band <- function(result_df) {
  band_names <- c("Short","Medium","Long")
  p_names    <- c("pS","pM","pL")
  
  beta_mat <- as.matrix(result_df[, band_names])
  rownames(beta_mat) <- sprintf("%.2f", result_df$Quantile)
  colnames(beta_mat) <- band_names
  
  sig_mat <- matrix("", nrow = nrow(beta_mat), ncol = ncol(beta_mat),
                    dimnames = dimnames(beta_mat))
  
  for (i in seq_len(nrow(beta_mat))) {
    for (j in seq_len(ncol(beta_mat))) {
      pval <- result_df[i, p_names[j]]
      if (!is.na(pval)) {
        if (pval < 0.01)      sig_mat[i, j] <- "***"
        else if (pval < 0.05) sig_mat[i, j] <- "**"
        else if (pval < 0.10) sig_mat[i, j] <- "*"
      }
    }
  }
  list(beta = beta_mat, sig = sig_mat)
}

BS_direct <- make_beta_sig_band(result_direct)
BS_int    <- make_beta_sig_band(result_interaction)
BS_a      <- make_beta_sig_band(result_path_a)
BS_b      <- make_beta_sig_band(result_path_b)

make_wqr_df_band <- function(beta_mat, sig_mat, tau_vals) {
  q_vals   <- as.numeric(rownames(beta_mat))
  horizons <- colnames(beta_mat)
  
  df_list <- list()
  idx <- 1L
  for (i in seq_along(q_vals)) {
    for (j in seq_along(horizons)) {
      df_list[[idx]] <- data.frame(
        Quantile_num = q_vals[i],
        Horizon      = horizons[j],
        beta         = beta_mat[i, j],
        sig          = sig_mat[i, j],
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  df <- do.call(rbind, df_list)
  
  df$Horizon <- factor(df$Horizon, levels = c("Short","Medium","Long"))
  df$Quantile <- factor(sprintf("%.2f", df$Quantile_num),
                        levels = sprintf("%.2f", tau_vals))
  df
}

df_direct   <- make_wqr_df_band(BS_direct$beta, BS_direct$sig, tau_vals = tau)
df_int      <- make_wqr_df_band(BS_int$beta,    BS_int$sig,    tau_vals = tau)
df_a        <- make_wqr_df_band(BS_a$beta,      BS_a$sig,      tau_vals = tau)
df_b        <- make_wqr_df_band(BS_b$beta,      BS_b$sig,      tau_vals = tau)
df_indirect <- make_wqr_df_band(beta_mat_ind,   sig_mat_ind,   tau_vals = tau)

palette_bands <- "green_red"
pal_bands <- switch(
  palette_bands,
  "green_red"        = colorRampPalette(c("darkgreen", "yellow", "firebrick"))(20),
  "blue_red"         = colorRampPalette(c("navy", "white", "firebrick3"))(20),
  "purple_orange"    = colorRampPalette(c("purple4", "plum2", "darkorange2"))(20),
  "teal_orange"      = colorRampPalette(c("darkslategray4", "lightcyan", "darkorange2"))(20),
  "grey_gold"        = colorRampPalette(c("grey15", "grey85", "goldenrod2"))(20),
  "green_orange_red" = colorRampPalette(c("darkseagreen1", "orange", "red"))(20),
  colorRampPalette(c("darkseagreen1", "orange", "red"))(20)
)

plot_wqr_band <- function(df, title_text) {
  levelplot(
    beta ~ Quantile * Horizon,
    data = df,
    col.regions = pal_bands,
    main = list(title_text, cex = 1.1),
    xlab = list("Quantiles", cex = 1.0),
    ylab = list("Time Horizons", cex = 1.0),
    scales = list(x = list(rot = 45, cex = 1.0),
                  y = list(cex = 1.0)),
    panel = function(x, y, z, subscripts, ...) {
      panel.levelplot(x, y, z, subscripts, ...)
      sig_sub <- df$sig[subscripts]
      for (k in seq_along(subscripts)) {
        if (sig_sub[k] != "") panel.text(x[k], y[k], sig_sub[k], cex = 1.2)
      }
    }
  )
}

p_direct   <- plot_wqr_band(df_direct,   paste0("Direct: ", main_label, " -> ", dep_label))
p_int      <- plot_wqr_band(df_int,      paste0("Interaction: ", main_label, "×", mod_label, " -> ", dep_label))
p_a        <- plot_wqr_band(df_a,        paste0("Path a: ", main_label, " -> ", mod_label))
p_b        <- plot_wqr_band(df_b,        paste0("Path b: ", mod_label, " -> ", dep_label, " | ", main_label))
p_indirect <- plot_wqr_band(df_indirect, "Indirect: a(τ)*b(τ)")

## ---- Save tables to Excel --------------------------------------------------
sheets[["Bands_Direct_Y_on_X"]]           <- result_direct
sheets[["Bands_Interaction_XZ_on_Y"]]     <- result_interaction
sheets[["Bands_Path_a_X_to_Z"]]           <- result_path_a
sheets[["Bands_Path_b_Z_to_Y_given_X"]]   <- result_path_b
sheets[["Bands_Indirect_a_times_b"]]      <- indirect_band

## ---- PNG export ------------------------------------------------------------
if (save_png_bands) {
  fname_base <- paste0("WQR_ModMed_Bands_", data_freq, "_", palette_bands, "_")
  
  if (plot_mode_bands == "direct") {
    png(paste0(fname_base, "direct.png"), width = 2600, height = 2000, units = "px", res = 300)
    print(p_direct); dev.off()
    
  } else if (plot_mode_bands == "interaction") {
    png(paste0(fname_base, "interaction.png"), width = 2600, height = 2000, units = "px", res = 300)
    print(p_int); dev.off()
    
  } else if (plot_mode_bands == "a") {
    png(paste0(fname_base, "a.png"), width = 2600, height = 2000, units = "px", res = 300)
    print(p_a); dev.off()
    
  } else if (plot_mode_bands == "b") {
    png(paste0(fname_base, "b.png"), width = 2600, height = 2000, units = "px", res = 300)
    print(p_b); dev.off()
    
  } else if (plot_mode_bands == "indirect") {
    png(paste0(fname_base, "indirect.png"), width = 2600, height = 2000, units = "px", res = 300)
    print(p_indirect); dev.off()
    
  } else {  # "all"
    png(paste0(fname_base, "ALL.png"), width = 2600, height = 5200, units = "px", res = 300)
    grid.arrange(p_direct, p_int, p_a, p_b, p_indirect, ncol = 1)
    dev.off()
  }
}

## ---- PANEL OUTPUT ----------------------------------------------------------
cat("\n================ BANDS (Moderation + Mediation; DETAILS ONLY) ==================\n")
print(p_direct)
print(p_int)
print(p_a)
print(p_b)
print(p_indirect)

## ── FINAL STEP: WRITE EVERYTHING TO EXCEL ───────────────────────────────────
write_xlsx(sheets, path = out_file)

cat("\nAll done. Bands saved to:\n", out_file, "\n")

