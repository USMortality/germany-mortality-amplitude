library(data.table)
library(ggplot2)
library(zoo)

# ============================================================
# 1. LOAD & PREPARE (same as before)
# ============================================================

pop_raw <- fread("germany_population.csv",
                 sep = ";", header = TRUE, dec = ",", encoding = "UTF-8")
pop <- pop_raw[Variante == 0]
age_cols <- paste0("Bev_", 0:99, "_", 1:100)
pop_total <- pop[, lapply(.SD, sum), by = Simulationsjahr, .SDcols = c("Bev", age_cols)]
setnames(pop_total, "Simulationsjahr", "year")

# Approximate age-specific annual mortality rates per 1000 (Germany ~2010)
asmr_approx <- c(
  rep(0.4, 5), rep(0.1, 10), rep(0.3, 10), rep(0.4, 10),
  rep(0.8, 10), rep(2.5, 10), rep(6.0, 10), rep(15.0, 10),
  rep(40.0, 10), rep(120.0, 10), rep(300.0, 5)
)

pop_matrix <- as.matrix(pop_total[, ..age_cols])
pop_total[, expected_deaths := as.numeric(pop_matrix %*% asmr_approx)]

# Mortality
mort <- fread("germany_deaths.csv", header = TRUE)
mort[, year := as.integer(sub(" W.*", "", date))]
mort[, week := as.integer(sub(".*W", "", date))]

# Demographic adjustment factor (ref = 2005)
ref_year <- 2005
ref_expected <- pop_total[year == ref_year, expected_deaths]

demo_factors <- pop_total[, .(year, expected_deaths,
                               demo_adj_factor = ref_expected / expected_deaths)]

mort2 <- merge(mort, demo_factors, by = "year", all.x = TRUE)
mort2 <- mort2[!is.na(demo_adj_factor)]
mort2[, deaths_adj := deaths * demo_adj_factor]

# ============================================================
# 2. BUILD TIME SERIES (2000+, where weekly data is real)
# ============================================================

# Filter to 2000-2025 and ensure sorted
d <- mort2[year >= 2000 & year <= 2025][order(year, week)]

# For STL we need a regular ts object. Weekly = frequency 52.
# Some years have 53 weeks - trim to 52 for clean ts, or handle carefully.
# Approach: create a ts with frequency=52, using all weeks linearly.

cat("Data range:", min(d$year), "W", min(d[year == min(year), week]),
    "to", max(d$year), "W", max(d[year == max(year), week]), "\n")
cat("Total weeks:", nrow(d), "\n")

# Create ts objects
ts_raw <- ts(d$deaths, start = c(2000, 1), frequency = 52)
ts_adj <- ts(d$deaths_adj, start = c(2000, 1), frequency = 52)

# ============================================================
# 3. STL DECOMPOSITION
# ============================================================

# s.window = "periodic" for fixed seasonal, or a number for slowly varying seasonal
# We use a number to allow the seasonal component to evolve over time
stl_raw <- stl(ts_raw, s.window = 13, t.window = 52 * 3, robust = TRUE)
stl_adj <- stl(ts_adj, s.window = 13, t.window = 52 * 3, robust = TRUE)

# Extract components into data.table
d[, trend_raw      := as.numeric(stl_raw$time.series[, "trend"])]
d[, seasonal_raw   := as.numeric(stl_raw$time.series[, "seasonal"])]
d[, remainder_raw  := as.numeric(stl_raw$time.series[, "remainder"])]

d[, trend_adj      := as.numeric(stl_adj$time.series[, "trend"])]
d[, seasonal_adj   := as.numeric(stl_adj$time.series[, "seasonal"])]
d[, remainder_adj  := as.numeric(stl_adj$time.series[, "remainder"])]

# Decimal date for plotting
d[, date_dec := year + (week - 1) / 52]

# ============================================================
# 4. Z-SCORES
# ============================================================

# Z-score of remainder: how many SDs away from 0 is the remainder?
# Use rolling SD or overall SD. Rolling is more fair (variance may change).
# Let's use a 3-year rolling window for SD estimation.
window <- 52 * 3  # 3 years

d[, zscore_raw := {
  z <- numeric(.N)
  for (i in seq_len(.N)) {
    lo <- max(1, i - window %/% 2)
    hi <- min(.N, i + window %/% 2)
    sd_local <- sd(remainder_raw[lo:hi], na.rm = TRUE)
    z[i] <- remainder_raw[i] / sd_local
  }
  z
}]

d[, zscore_adj := {
  z <- numeric(.N)
  for (i in seq_len(.N)) {
    lo <- max(1, i - window %/% 2)
    hi <- min(.N, i + window %/% 2)
    sd_local <- sd(remainder_adj[lo:hi], na.rm = TRUE)
    z[i] <- remainder_adj[i] / sd_local
  }
  z
}]

# Also compute a simpler version: z-score relative to the full-period SD
d[, zscore_raw_global := remainder_raw / sd(remainder_raw, na.rm = TRUE)]
d[, zscore_adj_global := remainder_adj / sd(remainder_adj, na.rm = TRUE)]

cat("\nSTL decomposition complete.\n")
cat("Seasonal amplitude (raw) range:", round(range(d$seasonal_raw)), "\n")
cat("Seasonal amplitude (adj) range:", round(range(d$seasonal_adj)), "\n")

# ============================================================
# 5. PLOTS
# ============================================================

theme_set(theme_minimal(base_size = 12) +
          theme(plot.title = element_text(face = "bold", size = 14),
                plot.subtitle = element_text(size = 11, color = "grey30"),
                panel.grid.minor = element_blank(),
                strip.text = element_text(face = "bold", size = 11)))

# --- PLOT A: STL decomposition panels (RAW) ---
stl_long_raw <- melt(d, id.vars = "date_dec",
                     measure.vars = c("deaths", "trend_raw", "seasonal_raw", "remainder_raw"),
                     variable.name = "component", value.name = "value")
stl_long_raw[, component := factor(component,
  levels = c("deaths", "trend_raw", "seasonal_raw", "remainder_raw"),
  labels = c("Raw deaths", "Trend", "Seasonal", "Remainder"))]

pA <- ggplot(stl_long_raw, aes(x = date_dec, y = value)) +
  geom_line(linewidth = 0.3, color = "grey30") +
  facet_wrap(~component, ncol = 1, scales = "free_y") +
  labs(title = "STL Decomposition: Raw Weekly Deaths (Germany)",
       x = "Year", y = NULL) +
  scale_x_continuous(breaks = seq(2000, 2025, 5))

ggsave("stl_raw.png", pA, width = 14, height = 10, dpi = 150)

# --- PLOT B: STL decomposition panels (ADJUSTED) ---
stl_long_adj <- melt(d, id.vars = "date_dec",
                     measure.vars = c("deaths_adj", "trend_adj", "seasonal_adj", "remainder_adj"),
                     variable.name = "component", value.name = "value")
stl_long_adj[, component := factor(component,
  levels = c("deaths_adj", "trend_adj", "seasonal_adj", "remainder_adj"),
  labels = c("Demographic-adjusted deaths", "Trend", "Seasonal", "Remainder"))]

pB <- ggplot(stl_long_adj, aes(x = date_dec, y = value)) +
  geom_line(linewidth = 0.3, color = "steelblue4") +
  facet_wrap(~component, ncol = 1, scales = "free_y") +
  labs(title = "STL Decomposition: Demographic-Adjusted Weekly Deaths (ref: 2005)",
       subtitle = "Population aging effect removed - what remains is genuine mortality change",
       x = "Year", y = NULL) +
  scale_x_continuous(breaks = seq(2000, 2025, 5))

ggsave("stl_adjusted.png", pB, width = 14, height = 10, dpi = 150)

# --- PLOT C: Seasonal component comparison (the key chart) ---
pC <- ggplot(d, aes(x = date_dec)) +
  geom_line(aes(y = seasonal_raw, color = "Raw"), linewidth = 0.4) +
  geom_line(aes(y = seasonal_adj, color = "Demographic-adjusted"), linewidth = 0.4) +
  scale_color_manual(values = c("Raw" = "black", "Demographic-adjusted" = "steelblue")) +
  labs(title = "STL Seasonal Component: Raw vs. Demographic-Adjusted",
       subtitle = "The growing amplitude in raw data shrinks substantially after adjusting for aging",
       x = "Year", y = "Seasonal component (deaths)", color = NULL) +
  scale_x_continuous(breaks = seq(2000, 2025, 5)) +
  theme(legend.position = "top")

ggsave("stl_seasonal_comparison.png", pC, width = 14, height = 5, dpi = 150)

# --- PLOT D: Z-score chart (remainder) ---
# Color by magnitude: red for excess, blue for deficit
pD_raw <- ggplot(d, aes(x = date_dec, y = zscore_raw_global)) +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_hline(yintercept = c(-3, 3), linetype = "dotted", color = "red", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_col(aes(fill = zscore_raw_global), width = 1/52, show.legend = FALSE) +
  scale_fill_gradient2(low = "steelblue", mid = "grey80", high = "tomato",
                       midpoint = 0, limits = c(-5, 5), oob = scales::squish) +
  labs(title = "Z-Score of Remainder: Raw Deaths",
       subtitle = "After removing trend + seasonal. Red = excess mortality, blue = deficit",
       x = "Year", y = "Z-score (standard deviations)") +
  scale_x_continuous(breaks = seq(2000, 2025, 5)) +
  coord_cartesian(ylim = c(-5, 6))

pD_adj <- ggplot(d, aes(x = date_dec, y = zscore_adj_global)) +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_hline(yintercept = c(-3, 3), linetype = "dotted", color = "red", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_col(aes(fill = zscore_adj_global), width = 1/52, show.legend = FALSE) +
  scale_fill_gradient2(low = "steelblue", mid = "grey80", high = "tomato",
                       midpoint = 0, limits = c(-5, 5), oob = scales::squish) +
  labs(title = "Z-Score of Remainder: Demographic-Adjusted Deaths",
       subtitle = "Aging removed first, then STL. Anomalies here are genuinely unusual, not just 'more old people'",
       x = "Year", y = "Z-score (standard deviations)") +
  scale_x_continuous(breaks = seq(2000, 2025, 5)) +
  coord_cartesian(ylim = c(-5, 6))

ggsave("zscore_raw.png", pD_raw, width = 14, height = 5, dpi = 150)
ggsave("zscore_adjusted.png", pD_adj, width = 14, height = 5, dpi = 150)

# --- PLOT E: Combined z-score comparison (stacked) ---
library(patchwork)

pE <- (pD_raw / pD_adj) +
  plot_annotation(
    title = "Germany: Excess Mortality Z-Scores — Raw vs. Demographic-Adjusted",
    subtitle = "How much of the 'excess' is just an aging population?",
    theme = theme(plot.title = element_text(face = "bold", size = 15),
                  plot.subtitle = element_text(size = 12, color = "grey30"))
  )

ggsave("zscore_comparison.png", pE, width = 14, height = 9, dpi = 150)

# --- PLOT F: Trend comparison ---
pF <- ggplot(d, aes(x = date_dec)) +
  geom_line(aes(y = trend_raw, color = "Raw trend"), linewidth = 1) +
  geom_line(aes(y = trend_adj, color = "Demographic-adjusted trend"), linewidth = 1) +
  scale_color_manual(values = c("Raw trend" = "black",
                                "Demographic-adjusted trend" = "steelblue")) +
  labs(title = "STL Trend Component: Raw vs. Demographic-Adjusted",
       subtitle = "The upward trend in raw deaths largely flattens after removing population aging",
       x = "Year", y = "Trend (weekly deaths)", color = NULL) +
  scale_x_continuous(breaks = seq(2000, 2025, 5)) +
  theme(legend.position = "top")

ggsave("stl_trend_comparison.png", pF, width = 14, height = 5, dpi = 150)

# ============================================================
# 6. SUMMARY STATS
# ============================================================
cat("\n====================================================\n")
cat("STL + Z-SCORE SUMMARY\n")
cat("====================================================\n")

# Seasonal amplitude over time (from STL)
d[, period := fifelse(year <= 2007, "2000-2007",
              fifelse(year <= 2014, "2008-2014", "2015-2025"))]

seasonal_summary <- d[, .(
  seasonal_range_raw = max(seasonal_raw) - min(seasonal_raw),
  seasonal_range_adj = max(seasonal_adj) - min(seasonal_adj)
), by = period]

cat("\nSTL Seasonal amplitude by period:\n")
print(seasonal_summary)

# Notable z-score exceedances
cat("\nWeeks with |z-score| > 3 (raw):\n")
print(d[abs(zscore_raw_global) > 3, .(year, week, deaths,
         zscore = round(zscore_raw_global, 2))])

cat("\nWeeks with |z-score| > 3 (adjusted):\n")
print(d[abs(zscore_adj_global) > 3, .(year, week, deaths_adj = round(deaths_adj),
         zscore = round(zscore_adj_global, 2))])

# Trend change
cat("\nTrend (weekly deaths):\n")
cat(sprintf("  Raw:      %.0f (2000) -> %.0f (2024) = %+.0f\n",
    d[year == 2000 & week == 26, trend_raw],
    d[year == 2024 & week == 26, trend_raw],
    d[year == 2024 & week == 26, trend_raw] - d[year == 2000 & week == 26, trend_raw]))
cat(sprintf("  Adjusted: %.0f (2000) -> %.0f (2024) = %+.0f\n",
    d[year == 2000 & week == 26, trend_adj],
    d[year == 2024 & week == 26, trend_adj],
    d[year == 2024 & week == 26, trend_adj] - d[year == 2000 & week == 26, trend_adj]))

cat("\nAll plots saved to working directory.\n")
