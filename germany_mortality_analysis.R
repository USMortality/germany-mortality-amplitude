library(data.table)
library(ggplot2)
library(zoo)

# ============================================================
# 1. LOAD DATA
# ============================================================

# --- Population pyramid (Destatis) ---
pop_raw <- fread("germany_population.csv",
                 sep = ";", header = TRUE, dec = ",", encoding = "UTF-8")

# Keep only Variante == 0 (historical/baseline)
pop <- pop_raw[Variante == 0]

# Sum male + female per year to get total population by single-year age
age_cols <- paste0("Bev_", 0:99, "_", 1:100)

pop_total <- pop[, lapply(.SD, sum), by = Simulationsjahr, .SDcols = c("Bev", age_cols)]
setnames(pop_total, "Simulationsjahr", "year")

# Compute elderly population (65+, 75+, 80+)
cols_65plus <- paste0("Bev_", 65:99, "_", 66:100)
cols_75plus <- paste0("Bev_", 75:99, "_", 76:100)
cols_80plus <- paste0("Bev_", 80:99, "_", 81:100)

pop_total[, pop_65plus := rowSums(.SD), .SDcols = cols_65plus]
pop_total[, pop_75plus := rowSums(.SD), .SDcols = cols_75plus]
pop_total[, pop_80plus := rowSums(.SD), .SDcols = cols_80plus]
pop_total[, share_65plus := pop_65plus / Bev]
pop_total[, share_75plus := pop_75plus / Bev]
pop_total[, share_80plus := pop_80plus / Bev]

cat("Population data years:", range(pop_total$year), "\n")
cat("Sample elderly shares (2000, 2013, 2024):\n")
print(pop_total[year %in% c(2000, 2013, 2024),
                .(year, Bev = round(Bev), pop_65plus = round(pop_65plus),
                  pop_75plus = round(pop_75plus), pop_80plus = round(pop_80plus),
                  share_65p = round(share_65plus, 3),
                  share_75p = round(share_75plus, 3),
                  share_80p = round(share_80plus, 3))])

# --- Weekly mortality data ---
mort <- fread("germany_deaths.csv", header = TRUE)

# Parse year and week from "YYYY WXX"
mort[, year := as.integer(sub(" W.*", "", date))]
mort[, week := as.integer(sub(".*W", "", date))]

# Create a decimal date for plotting
mort[, date_dec := year + (week - 1) / 52]

cat("\nMortality data years:", range(mort$year), "\n")
cat("Total rows:", nrow(mort), "\n")

# ============================================================
# 2. ANNUAL STATISTICS FROM WEEKLY DATA
# ============================================================

# For each year: compute annual deaths, seasonal amplitude (max - min),
# winter peak (max deaths in a week), summer trough (min)
annual_mort <- mort[, .(
  total_deaths   = sum(deaths, na.rm = TRUE),
  mean_weekly    = mean(deaths, na.rm = TRUE),
  max_weekly     = max(deaths, na.rm = TRUE),
  min_weekly     = min(deaths, na.rm = TRUE),
  amplitude      = max(deaths, na.rm = TRUE) - min(deaths, na.rm = TRUE),
  n_weeks        = .N
), by = year]

# Only keep years with full data (at least 50 weeks)
annual_mort <- annual_mort[n_weeks >= 50]

# ============================================================
# 3. MERGE POPULATION + MORTALITY
# ============================================================

merged <- merge(pop_total[, .(year, Bev, pop_65plus, pop_75plus, pop_80plus,
                               share_65plus, share_75plus, share_80plus)],
                annual_mort, by = "year")

cat("\nMerged data years:", range(merged$year), "\n")

# ============================================================
# 4. COMPUTE "EXPECTED DEATHS" FROM POPULATION STRUCTURE
# ============================================================
# The idea: use a FIXED set of age-specific mortality rates (from a reference year)
# and apply them to each year's actual population structure.
# The difference between actual deaths and these "expected" deaths tells us
# what is explained by demographics vs. other factors.

# We don't have age-specific death rates in this dataset, but we can use
# a simplified model: deaths ~ f(population structure)
#
# Key approach: compute what fraction of deaths we'd EXPECT just from
# the changing age structure, using a "mortality weight" per age group.
#
# Since elderly die at much higher rates, we use approximate German
# age-specific mortality rates (per 1000, roughly 2010 level):
# These are standard life-table rates for Germany.

# Approximate age-specific annual mortality rates per 1000 (Germany ~2010)
asmr_approx <- c(
  rep(0.4, 5),    # 0-4
  rep(0.1, 10),   # 5-14
  rep(0.3, 10),   # 15-24
  rep(0.4, 10),   # 25-34
  rep(0.8, 10),   # 35-44
  rep(2.5, 10),   # 45-54
  rep(6.0, 10),   # 55-64
  rep(15.0, 10),  # 65-74
  rep(40.0, 10),  # 75-84
  rep(120.0, 10), # 85-94
  rep(300.0, 5)   # 95-99
)
# This gives 100 values for ages 0-99

# Compute expected annual deaths for each year
pop_matrix <- as.matrix(pop_total[, ..age_cols])
expected_deaths <- pop_matrix %*% asmr_approx  # pop is in thousands, rate is per 1000 => actual deaths

pop_total[, expected_deaths_demographic := as.numeric(expected_deaths)]

# Merge into main table
merged <- merge(merged,
                pop_total[, .(year, expected_deaths_demographic)],
                by = "year")

# Compute ratio: actual / expected (demographic-only)
merged[, death_ratio := total_deaths / expected_deaths_demographic]

# ============================================================
# 5. COMPUTE A "DEMOGRAPHIC-ADJUSTED" DEATH SERIES
# ============================================================
# For the weekly data: scale weekly deaths by the ratio of
# reference-year demographic expectation / current-year demographic expectation
# This removes the effect of population aging.

ref_year <- 2005  # Use 2005 as reference
ref_expected <- merged[year == ref_year, expected_deaths_demographic]

# Weekly adjustment factor per year
merged[, demo_adj_factor := ref_expected / expected_deaths_demographic]

# Apply to weekly data
mort_adj <- merge(mort, merged[, .(year, demo_adj_factor, expected_deaths_demographic,
                                    share_65plus, share_75plus, share_80plus)],
                  by = "year", all.x = TRUE)
mort_adj <- mort_adj[!is.na(demo_adj_factor)]
mort_adj[, deaths_adj := deaths * demo_adj_factor]

cat("\nDemographic adjustment factors (sample):\n")
print(merged[year %in% c(2000, 2005, 2010, 2013, 2015, 2020, 2024),
             .(year, total_deaths, expected_deaths_demographic = round(expected_deaths_demographic),
               demo_adj_factor = round(demo_adj_factor, 3),
               share_75p = round(share_75plus, 3))])

# ============================================================
# 6. PLOTS
# ============================================================

theme_set(theme_minimal(base_size = 13) +
          theme(plot.title = element_text(face = "bold"),
                panel.grid.minor = element_blank()))

# NOTE: Pre-2000 data from UN source has identical weekly values (annual avg repeated).
# We focus on 2000+ where Destatis provides actual weekly resolution.

# --- PLOT 1: Weekly deaths raw vs demographic-adjusted ---
p1 <- ggplot(mort_adj[year >= 2000], aes(x = date_dec)) +
  geom_line(aes(y = deaths, color = "Raw weekly deaths"), alpha = 0.6, linewidth = 0.3) +
  geom_line(aes(y = deaths_adj, color = "Demographic-adjusted\n(ref: 2005)"),
            alpha = 0.6, linewidth = 0.3) +
  scale_color_manual(values = c("Raw weekly deaths" = "black",
                                "Demographic-adjusted\n(ref: 2005)" = "steelblue")) +
  labs(title = "Germany: Weekly Deaths - Raw vs. Demographic-Adjusted",
       subtitle = "Adjusted = scaled to 2005 age structure (removes effect of population aging)",
       x = "Year", y = "Weekly deaths", color = NULL) +
  scale_x_continuous(breaks = seq(2000, 2025, 5)) +
  theme(legend.position = "top")

ggsave("plot1_raw_vs_adjusted.png", p1, width = 14, height = 6, dpi = 150)

# --- PLOT 2: Seasonal amplitude over time + elderly share ---
annual_adj <- mort_adj[, .(
  amplitude_raw = max(deaths) - min(deaths),
  amplitude_adj = max(deaths_adj) - min(deaths_adj),
  mean_deaths   = mean(deaths),
  mean_adj      = mean(deaths_adj),
  share_75plus  = share_75plus[1]
), by = year]
annual_adj <- annual_adj[year <= 2025]

# Relative amplitude (amplitude / mean) to see proportional change
annual_adj[, rel_amp_raw := amplitude_raw / mean_deaths]
annual_adj[, rel_amp_adj := amplitude_adj / mean_adj]

p2 <- ggplot(annual_adj[year >= 2000]) +
  geom_line(aes(x = year, y = amplitude_raw, color = "Raw amplitude"), linewidth = 0.8) +
  geom_line(aes(x = year, y = amplitude_adj, color = "Demographic-adjusted amplitude"), linewidth = 0.8) +
  geom_smooth(aes(x = year, y = amplitude_raw, color = "Raw amplitude"),
              method = "loess", se = FALSE, linetype = "dashed", linewidth = 0.5) +
  geom_smooth(aes(x = year, y = amplitude_adj, color = "Demographic-adjusted amplitude"),
              method = "loess", se = FALSE, linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("Raw amplitude" = "black",
                                "Demographic-adjusted amplitude" = "steelblue")) +
  labs(title = "Seasonal Amplitude of Deaths (Max - Min per Year)",
       subtitle = "How much of the growing amplitude is explained by aging?",
       x = "Year", y = "Weekly deaths (max - min)", color = NULL) +
  theme(legend.position = "top")

ggsave("plot2_amplitude.png", p2, width = 12, height = 6, dpi = 150)

# --- PLOT 3: Elderly population share over time ---
p3 <- ggplot(pop_total[year >= 1990 & year <= 2025]) +
  geom_line(aes(x = year, y = share_65plus * 100, color = "65+"), linewidth = 1) +
  geom_line(aes(x = year, y = share_75plus * 100, color = "75+"), linewidth = 1) +
  geom_line(aes(x = year, y = share_80plus * 100, color = "80+"), linewidth = 1) +
  geom_vline(xintercept = 2013, linetype = "dashed", color = "red", alpha = 0.5) +
  annotate("text", x = 2013.5, y = 5, label = "~2013", color = "red", hjust = 0) +
  scale_color_manual(values = c("65+" = "#1b9e77", "75+" = "#d95f02", "80+" = "#7570b3")) +
  labs(title = "Germany: Share of Elderly Population",
       subtitle = "Note inflection around 2013 as post-war baby boomers age",
       x = "Year", y = "% of total population", color = "Age group") +
  theme(legend.position = "top")

ggsave("plot3_elderly_share.png", p3, width = 12, height = 6, dpi = 150)

# --- PLOT 4: Scatter - elderly share vs amplitude ---
p4 <- ggplot(annual_adj[year >= 2000], aes(x = share_75plus * 100, y = amplitude_raw)) +
  geom_point(aes(color = year), size = 2.5) +
  geom_smooth(method = "lm", se = TRUE, color = "red", linewidth = 0.8) +
  scale_color_viridis_c() +
  labs(title = "Correlation: 75+ Population Share vs. Seasonal Death Amplitude",
       x = "Population share 75+ (%)",
       y = "Seasonal amplitude (max - min weekly deaths)",
       color = "Year") +
  theme(legend.position = "right")

# Add R-squared annotation
model <- lm(amplitude_raw ~ share_75plus, data = annual_adj[year >= 2000])
r2 <- round(summary(model)$r.squared, 3)
p4 <- p4 + annotate("text", x = min(annual_adj[year >= 2000, share_75plus]) * 100 + 0.5,
                     y = max(annual_adj[year >= 2000, amplitude_raw]) * 0.95,
                     label = paste0("R² = ", r2), size = 5, fontface = "bold")

ggsave("plot4_correlation.png", p4, width = 10, height = 7, dpi = 150)

# --- PLOT 5: Decomposition - actual vs expected deaths (annual) ---
p5 <- ggplot(merged[year >= 1990 & year <= 2025]) +
  geom_line(aes(x = year, y = total_deaths / 1000, color = "Actual deaths"), linewidth = 1) +
  geom_line(aes(x = year, y = expected_deaths_demographic / 1000,
                color = "Expected from demographics\n(fixed age-specific rates)"), linewidth = 1) +
  scale_color_manual(values = c("Actual deaths" = "black",
                                "Expected from demographics\n(fixed age-specific rates)" = "tomato")) +
  labs(title = "Annual Deaths: Actual vs. Expected from Demographic Structure Alone",
       subtitle = "Expected uses approximate age-specific mortality rates applied to each year's population pyramid",
       x = "Year", y = "Annual deaths (thousands)", color = NULL) +
  scale_y_continuous(labels = scales::comma) +
  theme(legend.position = "top")

ggsave("plot5_actual_vs_expected.png", p5, width = 12, height = 6, dpi = 150)

# --- PLOT 6: The key insight - ASMR vs crude rate ---
# Show that ASMR can be flat/declining while crude deaths rise
mort_annual_asmr <- mort[, .(
  mean_asmr_who = mean(asmr_who, na.rm = TRUE),
  mean_cmr      = mean(cmr, na.rm = TRUE),
  total_deaths  = sum(deaths, na.rm = TRUE)
), by = year]
mort_annual_asmr <- mort_annual_asmr[!is.nan(mean_asmr_who) & year >= 2000 & year <= 2025]

if (nrow(mort_annual_asmr) > 5) {
  p6 <- ggplot(mort_annual_asmr) +
    geom_line(aes(x = year, y = mean_cmr, color = "Crude mortality rate (CMR)"), linewidth = 1) +
    geom_line(aes(x = year, y = mean_asmr_who, color = "Age-standardized (ASMR WHO)"), linewidth = 1) +
    scale_color_manual(values = c("Crude mortality rate (CMR)" = "black",
                                  "Age-standardized (ASMR WHO)" = "steelblue")) +
    labs(title = "Germany: Crude vs. Age-Standardized Mortality Rate",
         subtitle = "ASMR normalizes away aging - CMR shows the real burden on the system",
         x = "Year", y = "Mortality rate (per 1000 per week)", color = NULL) +
    theme(legend.position = "top")
  ggsave("plot6_cmr_vs_asmr.png", p6, width = 12, height = 6, dpi = 150)
  cat("\nPlot 6 saved (CMR vs ASMR).\n")
} else {
  cat("\nNot enough ASMR data for plot 6.\n")
}

# ============================================================
# 7. STATISTICAL SUMMARY
# ============================================================
cat("\n====================================================\n")
cat("STATISTICAL SUMMARY\n")
cat("====================================================\n\n")

# Correlation: elderly share vs amplitude
cat("Correlation between 75+ share and seasonal amplitude (2000-2025):\n")
cor_test <- cor.test(annual_adj[year >= 2000, share_75plus],
                     annual_adj[year >= 2000, amplitude_raw])
cat(sprintf("  Pearson r = %.3f, p-value = %.2e\n", cor_test$estimate, cor_test$p.value))

cat("\nLinear model: amplitude ~ share_75plus\n")
print(summary(model))

# How much of the amplitude growth is explained?
cat("\nAmplitude comparison (2000-2007 avg vs 2015-2024 avg):\n")
early <- annual_adj[year >= 2000 & year <= 2007, mean(amplitude_raw)]
late  <- annual_adj[year >= 2015 & year <= 2024, mean(amplitude_raw)]
early_adj <- annual_adj[year >= 2000 & year <= 2007, mean(amplitude_adj)]
late_adj  <- annual_adj[year >= 2015 & year <= 2024, mean(amplitude_adj)]

cat(sprintf("  Raw amplitude:      %.0f -> %.0f  (%.1f%% increase)\n",
            early, late, (late/early - 1) * 100))
cat(sprintf("  Adjusted amplitude: %.0f -> %.0f  (%.1f%% increase)\n",
            early_adj, late_adj, (late_adj/early_adj - 1) * 100))
cat(sprintf("  => Demographics explain ~%.0f%% of the amplitude increase\n",
            (1 - (late_adj/early_adj - 1) / (late/early - 1)) * 100))

cat("\nAll plots saved to working directory.\n")
