library(dplyr)
library(lubridate)
library(dlnm)
library(mgcv)
library(MASS)
library(ggplot2)
library(sf)
library(scales)
library(plotly)
library(grid)
library(tidyr)

## ---- Data ----
d   <- readRDS("daily_albo.rds")
geo <- st_read("ovitraps_2023_ch.gpkg")

geo <- geo %>% 
  dplyr::select(fallen_id, geom)

d <- d %>% 
  mutate(
    large  = ifelse(is.na(regentonnen), 0, regentonnen),
    medium = ifelse(is.na(medium),      0, medium),
    small  = ifelse(is.na(small),       0, small),
    bti    = small + medium
  ) %>%
  left_join(geo, by = "fallen_id") %>%
  st_as_sf()

coords <- st_coordinates(d)
d <- d %>% mutate(lon = coords[, 1], lat = coords[, 2])

## ---- Counterfactual-ready prep ----
d <- d %>%
  mutate(
    day   = as.Date(kontrolle),
    month = factor(lubridate::month(day), levels = 1:12, labels = month.abb)
  ) %>%
  arrange(fallen_id, day)

d_model <- d %>% 
  filter(!is.na(albo)) %>% 
  arrange(fallen_id, day)

bti_baseline <- 0.01
d <- d %>% mutate(bti = (small + medium) + bti_baseline)

## ---- DLNM cross-basis ----
bk <- range(d$bti, na.rm = TRUE)

cb_treatment <- crossbasis(
  d$bti,
  lag    = c(0, 28),
  argvar = list(fun = "bs", df = 3, Boundary.knots = c(0, 100)),
  arglag = list(fun = "ns", df = 4),
  group  = d$fallen_id
)

cb_treatment_model <- cb_treatment[!is.na(d$albo), , drop = FALSE]

d_model$cb_treatment_model1 <- cb_treatment_model

d_model <- d_model %>%
  mutate(
    fallen_id = factor(fallen_id),
    lon       = as.numeric(lon),
    lat       = as.numeric(lat)
  )

## ---- GAM (quasi-Poisson) ----
gam_model <- gam(
  I(albo + 1) ~ cb_treatment_model1 +
    s(prec,      k = 5,  bs = "cr") +
    s(temp_mean, k = 10, bs = "cr") +
    te(lon, lat, k = c(12, 12), bs = c("tp", "tp")) +
    s(fallen_id, bs = "re") +
    month +
    prop_sparse_veg_mean + prop_full_veg_mean,
  family   = quasipoisson(),
  method   = "REML",
  data     = d_model,
  na.action = na.exclude
)

summary(gam_model)

## ---- As-observed predictions ----
d_model$mu_obs <- as.numeric(
  predict(gam_model, newdata = d_model, type = "response")
)

## ---- Counterfactual: all Bti at baseline ----
d_cf <- d %>% mutate(bti = bti_baseline)

cb_treat_cf_all <- crossbasis(
  d_cf$bti,
  lag    = c(0, 28),
  argvar = list(fun = "bs", df = 3, Boundary.knots = c(0, 100)),
  arglag = list(fun = "ns", df = 4),
  group  = d_cf$fallen_id
)

cb_treat_cf <- cb_treat_cf_all[!is.na(d$albo), , drop = FALSE]

d_pred_cf <- d_model
d_pred_cf$cb_treatment_model1 <- cb_treat_cf

treated_idx <- which(d_model$bti > bti_baseline)

## ---- Counterfactual predictions ----
d_pred_cf$mu_cf <- as.numeric(
  predict(gam_model, newdata = d_pred_cf, type = "response")
)

## ---- Prevented eggs (point estimate) ----
diff_signed <- d_pred_cf$mu_cf - d_model$mu_obs
prevented   <- pmax(diff_signed, 0)

cat("Signed diff summary (mu_cf - mu_obs):\n")
print(summary(diff_signed))
cat("Signed diff (treated only):\n")
print(summary(diff_signed[treated_idx]))
cat(
  sprintf(
    "Totals — net: %s | prevented (clipped≥0): %s\n",
    comma(round(sum(diff_signed, na.rm = TRUE), 1)),
    comma(round(sum(prevented,   na.rm = TRUE), 1))
  )
)

## ---- MC uncertainty on prevented total ----
set.seed(42)
B        <- 300
beta_hat <- coef(gam_model)
Vb       <- vcov(gam_model)
LP_obs   <- predict(gam_model, newdata = d_model,   type = "lpmatrix")
LP_cf    <- predict(gam_model, newdata = d_pred_cf, type = "lpmatrix")

sim_sum <- function(b) {
  mu_obs <- gam_model$family$linkinv(as.numeric(LP_obs %*% b))
  mu_cf  <- gam_model$family$linkinv(as.numeric(LP_cf  %*% b))
  sum(pmax(mu_cf - mu_obs, 0), na.rm = TRUE)
}

betas  <- MASS::mvrnorm(B, beta_hat, Vb)
totals <- apply(betas, 1, sim_sum)
qs     <- quantile(totals, c(.025, .5, .975))

cat(
  sprintf(
    "Prevented eggs (MC 95%% CI): %s (%s–%s)\n",
    comma(round(qs[2])), comma(round(qs[1])), comma(round(qs[3]))
  )
)


## ---- Aggregate by trap ----
by_trap <- d_model %>%
  mutate(prevented = prevented) %>%
  group_by(fallen_id, lon, lat) %>%
  summarise(
    prevented_sum = sum(prevented, na.rm = TRUE),
    n_obs         = dplyr::n(),
    .groups       = "drop"
  ) %>%
  arrange(desc(prevented_sum))

print(head(by_trap, 10))

## =========================
## Model diagnostics & fit
## =========================
eps <- .Machine$double.eps

if (!("mu_obs" %in% names(d_model))) {
  d_model$mu_obs <- as.numeric(
    predict(gam_model, newdata = d_model, type = "response")
  )
}

d_model$res_raw  <- d_model$albo - d_model$mu_obs
d_model$res_pear <- residuals(gam_model, type = "pearson")
d_model$res_dev  <- residuals(gam_model, type = "deviance")

rmse   <- sqrt(mean((d_model$albo - d_model$mu_obs)^2, na.rm = TRUE))
mae    <- mean(abs(d_model$albo - d_model$mu_obs),    na.rm = TRUE)
cor_y_mu <- cor(d_model$albo, d_model$mu_obs, use = "complete.obs")

smry       <- summary(gam_model)
dev_expl   <- unname(smry$dev.expl)
r2_adj     <- unname(smry$r.sq)
dispersion <- sum(d_model$res_pear^2, na.rm = TRUE) / gam_model$df.residual

cat("\n=== Global fit metrics ===\n")
print(
  data.frame(
    RMSE              = rmse,
    MAE               = mae,
    COR               = cor_y_mu,
    Deviance_Explained = dev_expl,
    Adj_R2            = r2_adj,
    Dispersion        = dispersion
  )
)

cat("\n=== Residual summaries (raw / Pearson / deviance) ===\n")
print(summary(d_model$res_raw))
print(summary(d_model$res_pear))
print(summary(d_model$res_dev))

trap_err <- d_model %>%
  sf::st_drop_geometry() %>%
  group_by(fallen_id) %>%
  summarise(
    n    = n(),
    RMSE = sqrt(mean((albo - mu_obs)^2, na.rm = TRUE)),
    MAE  = mean(abs(albo - mu_obs),    na.rm = TRUE),
    COR  = if (sd(albo) < eps || sd(mu_obs) < eps) NA_real_ else
      cor(albo, mu_obs, use = "complete.obs"),
    .groups = "drop"
  ) %>%
  arrange(desc(RMSE))

cat("\n=== Worst traps by RMSE (top 10) ===\n")
print(head(trap_err, 10))

d_model2 <- d_model %>%
  sf::st_drop_geometry() %>%
  mutate(
    res_std  = as.numeric(scale(res_raw))
  )

top_outliers <- d_model2 %>%
  arrange(desc(abs(res_std))) %>%
  dplyr::select(fallen_id, day, albo, mu_obs, res_std) %>%
  slice_head(n = 20)

cat("\n=== Top 20 standardized residuals (with leverage) ===\n")
print(top_outliers)

calib <- d_model2 %>%
  mutate(dec = ntile(mu_obs, 10)) %>%
  group_by(dec) %>%
  summarise(
    pred_mean = mean(mu_obs, na.rm = TRUE),
    obs_mean  = mean(albo,   na.rm = TRUE),
    .groups   = "drop"
  )

cat("\n=== Calibration by fitted-decile ===\n")
print(calib)

ggplot(calib, aes(x = pred_mean, y = obs_mean, label = dec)) +
  geom_point() +
  geom_text(nudge_y = 0.02, size = 3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(
    title = "Calibration by fitted-decile",
    x     = "Mean fitted",
    y     = "Mean observed"
  ) +
  theme_minimal()

acf_overall <- tryCatch(
  acf(d_model2$res_pear, plot = FALSE)$acf[2],
  error = function(e) NA_real_
)

cat(
  sprintf(
    "\nLag-1 ACF (overall Pearson residuals): %s\n",
    ifelse(is.na(acf_overall), "NA", sprintf("%.3f", acf_overall))
  )
)

acf_by_trap <- d_model2 %>%
  arrange(fallen_id, day) %>%
  group_by(fallen_id) %>%
  summarise(
    acf1    = tryCatch(acf(res_pear, plot = FALSE)$acf[2], error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  arrange(desc(abs(acf1)))

cat("\n=== Traps with largest |ACF1| (top 10) ===\n")
print(head(acf_by_trap, 10))

ggplot(d_model2, aes(mu_obs, albo)) +
  geom_point(alpha = 0.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_smooth(method = "loess", se = FALSE, color = "steelblue") +
  scale_x_continuous(trans = "log1p") +
  scale_y_continuous(trans = "log1p") +
  labs(
    title = "Observed vs Fitted",
    x     = "Fitted mean (mu_obs)",
    y     = "Observed (albo)"
  ) +
  theme_minimal()

ggplot(d_model2, aes(mu_obs, res_pear)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.3) +
  geom_smooth(method = "loess", se = FALSE, color = "steelblue") +
  scale_x_continuous(trans = "log1p") +
  labs(
    title = "Pearson residuals vs fitted",
    x     = "Fitted mean (mu_obs)",
    y     = "Pearson residual"
  ) +
  theme_minimal()

vis.gam(
  gam_model,
  view      = c("lon", "lat"),
  plot.type = "contour",
  color     = "topo",
  too.far   = 0.05,
  main      = "Spatial effect of lon-lat on egg counts"
)

## =========================
## DLNM summaries & visuals
## =========================
bti_support <- d_model$bti
at_seq <- seq(
  from = 0,
  to   = ceiling(quantile(bti_support, 0.99, na.rm = TRUE)),
  by   = 1
)

cross_pred_bti <- crosspred(
  cb_treatment,
  model = gam_model,
  bylag = 1,
  at    = at_seq,
  cen   = bti_baseline
)

rr_data <- data.frame(
  Bti = cross_pred_bti$predvar,
  Relative_Risk = cross_pred_bti$allRRfit,
  Lower_CI      = cross_pred_bti$allRRlow,
  Upper_CI      = cross_pred_bti$allRRhigh
)


col_line   <- "#4C6A91"  
col_ribbon <- "#899DA4" 
col_base   <- "#A23B3B" 

width_in  <- 107 / 25.4  
height_in <- 3

p_rr <- ggplot(rr_data, aes(x = Bti, y = Relative_Risk)) +
  geom_ribbon(
    aes(ymin = Lower_CI, ymax = Upper_CI),
    fill  = col_ribbon,
    alpha = 0.30
  ) +
  geom_line(color = col_line, linewidth = 0.7) +
  geom_hline(
    yintercept = 1,
    linetype   = "dashed",
    color      = col_base,
    linewidth  = 0.5
  ) +
  labs(
    title = "Cumulative effect of Bti applications on egg counts",
    x     = "Bti applications",
    y     = "Relative rate reduction in egg counts (from 1)"
  ) +
  theme_minimal(base_size = 9, base_family = "Times") +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
    axis.title.x = element_text(size = 9),
    axis.title.y = element_text(size = 9),
    axis.text.x  = element_text(size = 8),
    axis.text.y  = element_text(size = 8),
    panel.grid.minor = element_line(colour = "#EDF0F2", linewidth = 0.2),
    panel.grid.major = element_line(colour = "#E2E6EA", linewidth = 0.3)
  )

p_rr

ggsave(
  "bti_cumulative_rr.png",
  plot   = p_rr,
  width  = width_in,
  height = height_in,
  units  = "in",
  dpi    = 300,
  bg     = "white"
)

ggsave(
  "bti_cumulative_rr.pdf",
  plot   = p_rr,
  width  = width_in,
  height = height_in,
  units  = "in",
)

max_lag <- 28  
lags <- 0:max_lag

red_bti_list <- lapply(lags, function(l) crossreduce(cb_treatment, gam_model, type = "lag", value = l, at = seq(0, 100, by = 1), cen = 0))

red_bti_df <-  do.call(rbind, lapply(seq_along(red_bti_list), function(i) {
  data.frame(
    lag = lags[i],  
    fit = mean(red_bti_list[[i]]$RRfit, na.rm = TRUE),           
    lci = mean(red_bti_list[[i]]$RRlow, na.rm = TRUE),         
    uci = mean(red_bti_list[[i]]$RRhigh, na.rm = TRUE)         
  )
}))

red_bti_high <- red_bti_df %>% 
  filter(uci < 1) %>% 
  arrange(uci)

print(red_bti_high)

at_seq <- if (exists("bk")) seq(ceiling(bk[1]), min(100, floor(bk[2])), by = 1) else seq(0, 100, by = 1)
lags   <- 0:28
cen    <- if (exists("bti_baseline")) bti_baseline else 0

red_bti_list <- lapply(lags, function(L) {
  crossreduce(cb_treatment, model = gam_model,
              type = "lag", value = L, at = at_seq, cen = cen)
})

plot_data <- do.call(rbind, lapply(seq_along(red_bti_list), function(i){
  data.frame(
    Bti = at_seq - cen,  
    RR  = red_bti_list[[i]]$RRfit,
    LCI = red_bti_list[[i]]$RRlow,
    UCI = red_bti_list[[i]]$RRhigh,
    lag = lags[i]
  )
}))

ncol_panels <- 8                   

n_panels <- length(unique(plot_data$lag))
n_cols   <- 8
width_in <- 6.0         
panel_ar <- 0.8               
panel_space <- 2.5


x_major_breaks <- c(0, 50, 100)        
x_minor_breaks <- seq(0, 100, 25)       

y_major_breaks <- c(0.8, 1.0, 1.2)      
y_minor_breaks <- seq(0.7, 1.2, 0.1)     


p <- ggplot(plot_data, aes(Bti, RR)) +
  geom_ribbon(aes(ymin = LCI, ymax = UCI), fill = col_ribbon, alpha = 0.35) +
  geom_line(color = col_line, linewidth = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = col_base, linewidth = 0.5) +
  facet_wrap(
    ~ lag, ncol = ncol_panels,
    labeller = labeller(lag = function(x) ifelse(x == 0, "Lag 0", paste0("Lag ", x)))
  ) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0.7, 1.2), clip = "off") +
  
  scale_x_continuous(breaks = x_major_breaks, minor_breaks = x_minor_breaks) +
  scale_y_continuous(breaks = y_major_breaks, minor_breaks = y_minor_breaks) +
  
  labs(
    title = "Effect of Bti Applications on Egg Counts Across Lags",
    x = "Bti applications",
    y = "Relative reduction in egg counts (from 1)"
  ) +
  
  theme_minimal(base_size = 10, base_family = "Times") +
  theme(
    plot.title       = element_text(
      family = "Times",
      size = 10,
      face = "bold",
      hjust = 0.5
    ),
    
    aspect.ratio     = panel_ar,
    panel.spacing.x  = unit(panel_space, "mm"),
    panel.spacing.y  = unit(panel_space, "mm"),
    plot.margin      = margin(2, 6, 2, 6, "mm"),
    
    panel.grid.minor.x = element_line(colour = "#EDF0F2", linewidth = 0.1),
    panel.grid.minor.y = element_line(colour = "#EDF0F2", linewidth = 0.1),
    panel.grid.major.x = element_line(colour = "#E2E6EA", linewidth = 0.15),
    panel.grid.major.y = element_line(colour = "#E2E6EA", linewidth = 0.15),
    
    strip.background = element_blank(),
    strip.text       = element_text(
      family = "Times",
      size   = 10,
      face   = "bold"
    ),
    
    axis.text.x      = element_text(
      family = "Times",
      size   = 10,
      angle  = 40,
      hjust  = 1,
      vjust  = 1
    ),
    axis.text.y      = element_text(
      family = "Times",
      size   = 10
    ),
    
    axis.ticks       = element_blank()
  )

p

facet_auto_height <- function(width_in, n_panels, ncol, panel_aspect = 0.6,
                              top_extra_in = 0.6, bottom_extra_in = 0.4) {
  nrow <- ceiling(n_panels / ncol)
  facet_w <- width_in / ncol
  facet_h <- facet_w * panel_aspect
  nrow * facet_h + top_extra_in + bottom_extra_in
}

height_in <- facet_auto_height(width_in, n_panels, n_cols, panel_aspect = panel_ar)

ggsave(
  "bti_lag_small_multiples.png",
  plot   = p,
  width  = width_in,      
  height = height_in,
  units  = "in",
  dpi    = 300,
  bg     = "white"
)

ggsave(
  "bti_lag_small_multiples.pdf",
  plot   = p,
  width  = width_in,    
  height = height_in,
  units  = "in"
)

lag_keep <- 5:14          
plot_sub <- subset(plot_data, lag %in% lag_keep)

ncol_panels <- 5
nrow_panels <- 2

p2 <- ggplot(plot_sub, aes(Bti, RR)) +
  geom_ribbon(aes(ymin = LCI, ymax = UCI), fill = col_ribbon, alpha = 0.35) +
  geom_line(color = col_line, linewidth = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = col_base, linewidth = 0.5) +
  facet_wrap(
    ~ lag, ncol = ncol_panels, nrow = nrow_panels,
    labeller = labeller(lag = function(x) ifelse(x == 0, "Lag 0", paste0("Lag ", x)))
  ) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0.7, 1.2), clip = "off") +
  scale_x_continuous(breaks = x_major_breaks, minor_breaks = x_minor_breaks) +
  scale_y_continuous(breaks = y_major_breaks, minor_breaks = y_minor_breaks) +
  labs(
    title = "Effect of Bti Applications on Egg Counts (Lags 5–14)",
    x = "Bti applications",
    y = "RR in egg counts (from 1)"
  ) +
  theme_minimal(base_size = 9, base_family = "Times") +
  theme(
    aspect.ratio       = panel_ar,
    panel.spacing.x    = unit(panel_space, "mm"),
    panel.spacing.y    = unit(panel_space, "mm"),
    plot.margin        = margin(2, 6, 2, 6, "mm"),
    
    plot.title         = element_text(
      family = "Times",
      face   = "bold",
      size   = 10,
      hjust  = 0.5
    ),
    
    legend.title       = element_text(
      family    = "Times",
      size      = 10,
      lineheight = 1
    ),
    legend.text        = element_text(
      family    = "Times",
      size      = 10,
      lineheight = 1
    ),
    
    panel.grid.minor.x = element_line(colour = "#EDF0F2", linewidth = 0.1),
    panel.grid.minor.y = element_line(colour = "#EDF0F2", linewidth = 0.1),
    panel.grid.major.x = element_line(colour = "#E2E6EA", linewidth = 0.15),
    panel.grid.major.y = element_line(colour = "#E2E6EA", linewidth = 0.15),
    
    strip.background   = element_blank(),
    strip.text         = element_text(
      family = "Times",
      size   = 7,
      face   = "bold"
    ),
    
    axis.text.x        = element_text(
      family = "Times",
      angle  = 40,
      hjust  = 1,
      vjust  = 1,
      size   = 4
    ),
    axis.text.y        = element_text(
      family = "Times",
      size   = 4
    ),
    axis.ticks         = element_blank()
  )

p2

facet_auto_height_fixedrows <- function(width_in, ncol, nrow, panel_aspect = 0.8,
                                        top_extra_in = 0.6, bottom_extra_in = 0.4) {
  facet_w <- width_in / ncol
  facet_h <- facet_w * panel_aspect
  nrow * facet_h + top_extra_in + bottom_extra_in
}

height_in2 <- facet_auto_height_fixedrows(
  width_in,
  ncol_panels,
  nrow_panels,
  panel_aspect = panel_ar
)

ggsave(
  "bti_lag_small_multiples_lag5_14.png",
  plot   = p2,
  width  = width_in,   
  height = height_in2,
  units  = "in",
  dpi    = 300,
  bg     = "white"
)

ggsave(
  "bti_lag_small_multiples_lag5_14.pdf",
  plot   = p2,
  width  = width_in,  
  height = height_in2,
  units  = "in"
)

## =========================
## Weekly eggs: observed vs CF (MC CI)
## =========================

ts_df <- d_model %>%
  sf::st_drop_geometry() %>%
  transmute(
    day,
    observed = albo,
    mu_obs   = mu_obs,
    mu_cf    = d_pred_cf$mu_cf
  )

wk  <- floor_date(ts_df$day, "week", week_start = 1)
grp <- as.integer(factor(wk, levels = sort(unique(wk))))
weeks_ordered <- sort(unique(wk))

rowsum_by_week <- function(v) {
  as.numeric(rowsum(v, group = grp, reorder = FALSE))
}

wk_observed <- rowsum_by_week(ts_df$observed)
wk_cf_pred  <- rowsum_by_week(ts_df$mu_cf)

mu_cf_point <- gam_model$family$linkinv(as.numeric(LP_cf %*% coef(gam_model)))
wk_cf_point <- rowsum_by_week(mu_cf_point)


cf_week_mat <- matrix(
  NA_real_,
  nrow = length(weeks_ordered),
  ncol = nrow(betas)
)

for (b in seq_len(nrow(betas))) {
  mu_cf_b <- gam_model$family$linkinv(as.numeric(LP_cf %*% betas[b, ]))
  cf_week_mat[, b] <- rowsum_by_week(mu_cf_b)
}

cf_week_med <- apply(cf_week_mat, 1, median,   na.rm = TRUE)
cf_week_lwr <- apply(cf_week_mat, 1, quantile, probs = 0.025, na.rm = TRUE)
cf_week_upr <- apply(cf_week_mat, 1, quantile, probs = 0.975, na.rm = TRUE)

weekly_df <- tibble(
  week     = weeks_ordered,
  observed = wk_observed,
  cf_point = wk_cf_point,
  cf_med   = cf_week_med,
  cf_lwr   = cf_week_lwr,
  cf_upr   = cf_week_upr
)

weekly_long <- weekly_df %>%
  mutate(
    cf  = cf_med,
    obs = observed
  ) %>%
  select(week, cf, obs, cf_lwr, cf_upr) %>%
  pivot_longer(
    c(cf, obs),
    names_to  = "series",
    values_to = "value"
  )

labels <- c(
  cf  = "CF (median, 95% CI)",
  obs = "Observed"
)
breaks <- c("cf", "obs")

gg_week_ci <- ggplot(weekly_long, aes(x = week)) +
  geom_ribbon(
    aes(
      ymin = cf_lwr,
      ymax = cf_upr,
      fill = "cf"
    ),
    alpha = 0.25,
    data  = subset(weekly_long, series == "cf")
  ) +
  geom_line(
    aes(
      y        = value,
      color    = series,
      linetype = series,
      fill     = series
    ),
    linewidth = 0.6
  ) +
  scale_y_continuous(labels = scales::comma) +
  scale_fill_manual(
    breaks = breaks,
    labels = labels,
    values = c(cf = "#899DA4", obs = "transparent")
  ) +
  scale_colour_manual(
    breaks = breaks,
    labels = labels,
    values = c(cf = "#4C6A91", obs = "#A23B3B")
  ) +
  scale_linetype_manual(
    breaks = breaks,
    labels = labels,
    values = c(cf = "solid", obs = "dashed")
  ) +
  labs(
    title    = "Weekly eggs: observed vs counterfactual (no Bti)",
    x        = NULL,
    y        = "Eggs per week",
    color    = NULL,
    fill     = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 9, base_family = "Times") +
  theme(
    plot.title = element_text(
      face  = "bold",
      size  = 10,
      hjust = 0.5
    ),
    legend.position      = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background    = element_rect(
      fill   = scales::alpha("white", 0.7),
      colour = NA
    ),
    legend.text = element_text(size = 10),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8)
  )

gg_week_ci

## =========================
## Trap-level seasonal metrics
## =========================

geo_traps <- geo %>% 
  dplyr::select(fallen_id, geom) %>% 
  distinct(fallen_id, .keep_all = TRUE)

trap_metrics <- d_model %>%
  sf::st_drop_geometry() %>%
  mutate(mu_cf = d_pred_cf$mu_cf) %>%
  group_by(fallen_id) %>%
  summarise(
    n_checks         = n(),
    obs_total        = sum(albo,    na.rm = TRUE),
    mu_obs_total     = sum(mu_obs,  na.rm = TRUE),
    cf_total         = sum(mu_cf,   na.rm = TRUE),
    net_prevented    = sum(mu_cf - mu_obs, na.rm = TRUE),
    prevented_pos    = sum(pmax(mu_cf - mu_obs, 0), na.rm = TRUE),
    obs_per_check    = obs_total     / n_checks,
    cf_per_check     = cf_total      / n_checks,
    prevented_per_ck = prevented_pos / n_checks,
    .groups          = "drop"
  ) %>%
  left_join(geo_traps, by = "fallen_id") %>%
  st_as_sf()

trap_metrics
