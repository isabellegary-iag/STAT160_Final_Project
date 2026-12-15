# Using CDC data for MMR vaccination coverage and reported measles cases
# Simulations will be done with various states to determine the effects 
# of vaccination coverage 

# Settings / libraries
source("project_functions.R")
library(knitr)
set.seed(1560)

# Simulation settings (same values as project_analysis.R)
pop_size          <- 10000
vaccine_eff       <- 0.97
Ro                <- 15
incubation_period <- 10
infectious_period <- 8
n_days            <- 365
n_state_sims      <- 100   # simulations per state
major_threshold   <- 50
herd_cov          <- (1 - 1 / Ro) / vaccine_eff

# where files will be saved
dir.create("results/cdc_states_results", showWarnings = FALSE)

cases <- read.csv("data/measles_cases.csv")
vacc_rates <- read.csv("data/measles_vaccines.csv")

# Cleaning the data
vacc_rates <- 
  vacc_rates %>%
  dplyr::select(Location,
         School.Year,
         Estimated.Percent.Vaccinated,
         Population.Size,
         Percent.Surveyed,
         Category) %>%
  drop_na(Location,
          School.Year,
          Estimated.Percent.Vaccinated,
          Population.Size) %>%
  mutate(Estimated.Percent.Vaccinated = 
           as.numeric(substr(Estimated.Percent.Vaccinated, 
                             1, 
                             nchar(Estimated.Percent.Vaccinated) - 1)))

# Get years of interest
recent_vacc_rates <- vacc_rates %>%
  filter(School.Year == "2025-26") %>%
  arrange(Estimated.Percent.Vaccinated)


# Observe locations
locations_rates <- unique(recent_vacc_rates$Location)
locations_cases <- unique(cases$Location)
# Find locations that do not match between data frames
nonmatch_in_rates <- anti_join(recent_vacc_rates, 
                   cases, 
                   by = "Location") %>% 
  distinct(Location)
nonmatch_in_cases <- anti_join(cases, 
          recent_vacc_rates, 
          by = "Location") %>% 
  distinct(Location)
# Remove these locations
recent_vacc_rates <- recent_vacc_rates %>%
  filter(!Location %in% nonmatch_in_rates$Location)

cases <- cases %>%
  filter(!Location %in% nonmatch_in_cases$Location)


# Reshaping the cases to long format
cases_long <- cases %>%
  select(Location, X2024, X2025, X2026) %>%
  pivot_longer(cols = starts_with("X"),
               names_to = "case_year",
               names_prefix = "X",  # "X2024" -> "2024"
               values_to = "cases") %>%
  mutate(case_year = as.integer(case_year))

# Summary table by year
case_summary <- cases_long %>%
  group_by(case_year) %>%
  summarize(total_cases = sum(cases, na.rm = TRUE),
            locations_w_cases = sum(cases > 0, na.rm = TRUE),
            median_cases = median(cases, na.rm = TRUE),
            max_cases = max(cases, na.rm = TRUE),
            max_location = Location[which.max(cases)])

kable(case_summary)
write_csv(case_summary, file.path("results/cdc_states_results", "cdc_case_summary_by_year.csv"))

# Distribution of cases
cases_hist <- ggplot(cases_long, aes(x = cases)) +
  geom_histogram(bins = 20, fill = "steelblue", color = "white") +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 100, 1000)) +
  facet_wrap(~ case_year, ncol = 1) +
  labs(x = "Measles cases (log scale)", y = "Number of locations") +
  theme_minimal()

cases_hist
ggsave(file.path("results/cdc_states_results", "cdc_cases_distribution.png"), cases_hist,
       width = 7, height = 7, dpi = 300, bg = "white")

# States with the most cases
top_states <- cases_long %>%
  group_by(Location) %>%
  summarize(total = sum(cases, na.rm = TRUE)) %>%
  slice_max(total, n = 10)

top_states_plot <- cases_long %>%
  filter(Location %in% top_states$Location) %>%
  mutate(Location = fct_reorder(Location, cases, .fun = sum)) %>%
  ggplot(aes(x = cases, y = Location, fill = factor(case_year))) +
  geom_col() +
  scale_fill_viridis_d(option = "plasma", end = 0.9) +
  labs(x = "Measles cases", y = NULL, fill = "Year",
       title = "Locations with the most measles cases, 2024-2026") +
  theme_minimal()

top_states_plot
ggsave(file.path("results/cdc_states_results", "cdc_top_states.png"), top_states_plot,
       width = 8, height = 5, dpi = 300, bg = "white")

# States with the least cases
low_states <- cases_long %>%
  group_by(Location) %>%
  summarize(total = sum(cases, na.rm = TRUE)) %>%
  slice_min(total, n = 10)

low_states_plot <- cases_long %>%
  filter(Location %in% low_states$Location) %>%
  mutate(Location = fct_reorder(Location, cases, .fun = sum)) %>%
  ggplot(aes(x = cases, y = Location, fill = factor(case_year))) +
  geom_col() +
  scale_fill_viridis_d(option = "plasma", end = 0.9) +
  labs(x = "Measles cases", y = NULL, fill = "Year",
       title = "Locations with the least measles cases, 2024-2026") +
  theme_minimal()

low_states_plot
ggsave(file.path("results/cdc_states_results", "cdc_low_states.png"), low_states_plot,
       width = 8, height = 5, dpi = 300, bg = "white")

# Looking at the year 2025-2026 specifically
# Summary of 2025 - 2026 coverage
coverage_summary <- recent_vacc_rates %>%
  summarize(n_locations   = n(),
            median = median(Estimated.Percent.Vaccinated),
            min = min(Estimated.Percent.Vaccinated),
            max = max(Estimated.Percent.Vaccinated),
            n_below_95 = sum(Estimated.Percent.Vaccinated < 95),
            pct_below_95 = mean(Estimated.Percent.Vaccinated < 95) * 100)

kable(coverage_summary, digits = 1)
write_csv(coverage_summary, file.path("results/cdc_states_results", "cdc_coverage_summary_2025_26.csv"))

# Distribution of coverage
coverage_hist <- ggplot(recent_vacc_rates, aes(x = Estimated.Percent.Vaccinated)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  geom_vline(xintercept = 95, linetype = "dashed") +
  geom_vline(xintercept = herd_cov * 100, linetype = "dotted", color = "red") +
  annotate("text", x = 95, y = Inf, label = "95% target",
           hjust = 1.1, vjust = 1.5) +
  annotate("text", x = herd_cov * 100, y = Inf, label = "Herd
immunity",
           hjust = -0.1, vjust = 1.2, color = "red") +
  labs(x = "Estimated % vaccinated (2025-26)", y = "Number of locations") +
  theme_minimal()

coverage_hist
ggsave(file.path("results/cdc_states_results", "cdc_coverage_distribution.png"), coverage_hist,
       width = 7, height = 5, dpi = 300, bg = "white")


# Ranking by coverage
coverage_rank_plot <- recent_vacc_rates %>%
  mutate(Location = fct_reorder(Location, Estimated.Percent.Vaccinated)) %>%
  ggplot(aes(x = Estimated.Percent.Vaccinated, y = Location)) +
  geom_point(aes(color = Estimated.Percent.Vaccinated < 95)) +
  geom_vline(xintercept = 95, linetype = "dashed") +
  scale_color_manual(values = c("grey50", "firebrick"),
                     labels = c("95% or above", "Below 95%")) +
  labs(x = "Estimated % vaccinated (2025-26)", y = NULL, color = NULL) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6))

coverage_rank_plot
ggsave(file.path("results/cdc_states_results", "cdc_coverage_ranking.png"), coverage_rank_plot,
       width = 6, height = 8, dpi = 300, bg = "white")

# Change over time
vacc_trend <- vacc_rates %>%
  group_by(School.Year) %>%
  summarize(median_cov = median(Estimated.Percent.Vaccinated))

coverage_trend_plot <- ggplot() +
  geom_line(data = vacc_rates,
            aes(x = School.Year, y = Estimated.Percent.Vaccinated, group = Location),
            alpha = 0.2) +
  geom_line(data = vacc_trend,
            aes(x = School.Year, y = median_cov, group = 1),
            color = "firebrick", linewidth = 1.2) +
  geom_hline(yintercept = 95, linetype = "dashed") +
  labs(x = "School year", y = "Estimated % vaccinated") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

coverage_trend_plot
ggsave(file.path("results/cdc_states_results", "cdc_coverage_trend.png"), coverage_trend_plot,
       width = 8, height = 5, dpi = 300, bg = "white")

# Cases compared with coverage
cases_vs_cov <- cases_long %>%
  filter(case_year == 2026) %>%
  inner_join(recent_vacc_rates, by = "Location")

cases_vs_cov_plot <- ggplot(cases_vs_cov, aes(x = Estimated.Percent.Vaccinated, y = cases)) +
  geom_point() +
  geom_text(data = slice_max(cases_vs_cov, cases, n = 5),
            aes(label = Location), vjust = -0.7, size = 3) +
  geom_vline(xintercept = 95, linetype = "dashed") +
  scale_y_continuous(trans = "log1p", breaks = c(0, 1, 10, 100, 1000)) +
  labs(x = "Estimated % vaccinated (2025-26)",
       y = "Measles cases in 2026 (log scale)") +
  theme_minimal()

cases_vs_cov_plot
ggsave(file.path("results/cdc_states_results", "cdc_cases_vs_coverage.png"), cases_vs_cov_plot,
       width = 7, height = 5, dpi = 300, bg = "white")

# Is there a statistically meaningful difference in cases
# for different vaccination rates?
corr_test <- cor.test(cases_vs_cov$Estimated.Percent.Vaccinated,
                      cases_vs_cov$cases,
                      method = "spearman",
                      exact = FALSE)

corr_results <- data.frame(
  rho = round(unname(corr_test$estimate), 3),
  p_value = signif(corr_test$p.value, 3),
  significant = corr_test$p.value < 0.05)

kable(corr_results)
write_csv(corr_results, file.path("results/cdc_states_results", "cdc_corr_coverage_vs_cases.csv"))


########## Connecting to project_functions
# What would simulation look like given CDC vaccination rates, does
# our simplified model predict cases similar to CDC case data?
# Each state is simulated as a community of 10,000 people with that state's
# 2025-26 kindergarten MMR coverage
# Everything else is held the same, so coverage is the only difference between states

# simulate each state
state_results_file <- file.path("results/cdc_states_results", "state_sims.rds")

# only run the simulations if they haven't been saved yet
if (file.exists(state_results_file)) {
  state_sims <- readRDS(state_results_file)
} else {
  set.seed(1560)
  # one set of simulations per state
  state_sims <- lapply(seq_len(nrow(recent_vacc_rates)), function(i) {
    run_many_sims(n_sims = n_state_sims,
                  pop_size = pop_size,
                  # CDC coverage is a percentage (e.g., 92.5) ->functions need a proportion (0.925)
                  vacc_cov = recent_vacc_rates$Estimated.Percent.Vaccinated[i] / 100,
                  vacc_eff = vaccine_eff,
                  n_days = n_days,
                  Ro = Ro,
                  incub_per = incubation_period,
                  inf_per = infectious_period) %>%
      summarize_sims() %>%
      mutate(Location = recent_vacc_rates$Location[i])
  }) %>%
    bind_rows()
  saveRDS(state_sims, state_results_file)
}

# Predicted outcomes for each state, joined with observed 2026 cases
# for each state: coverage, predicted infections per 10000, predicted prob of major outbreak, observed 2026 case
state_pred <- state_sims %>%
  group_by(Location, vacc_cov) %>%
  summarize(pred_median_size = median(final_size),
            pred_p_major     = mean(final_size > major_threshold),
            pred_p_ongoing   = mean(ongoing),
            .groups = "drop") %>%
  inner_join(cases_long %>% filter(case_year == 2026), by = "Location") %>%
  mutate(had_cases = cases > 0)

# Table of predicted vs observed, sorted by coverage
state_pred_table <- state_pred %>%
  arrange(vacc_cov) %>%
  transmute(Location,
            `Coverage (%)` = round(vacc_cov * 100, 1),
            `Predicted infections per 10,000 (median)` = pred_median_size,
            `Predicted P(major outbreak)` = round(pred_p_major, 2),
            `Observed cases, 2026` = cases)

kable(state_pred_table)
write_csv(state_pred_table, file.path("results/cdc_states_results", "state_predicted_vs_observed.csv"))


# 1 - Does the model rank states the same way the real data does?
# spearman correlation between predicted and observed values
# tests whethere the model ranks states the same way the real data does
pred_corr <- cor.test(state_pred$pred_median_size,
                      state_pred$cases,
                      method = "spearman",
                      exact = FALSE)

pred_corr_results <- data.frame(
  rho = round(unname(pred_corr$estimate), 3),
  p_value = signif(pred_corr$p.value, 3),
  significant = pred_corr$p.value < 0.05)

kable(pred_corr_results)
write_csv(pred_corr_results, file.path("results/cdc_states_results", "state_corr_predicted_vs_observed.csv"))

# 2. Predicted outbreak size vs observed cases
# make a scatterplot of predicted outbreak size against observed cases
pred_vs_obs_plot <- ggplot(state_pred, aes(x = pred_median_size, y = cases)) +
  geom_point() +
  geom_text(data = slice_max(state_pred, cases, n = 5, with_ties = FALSE),
            aes(label = Location), vjust = -0.7, size = 3) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 10, 100, 1000, 10000)) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 1, 10, 100, 1000)) +
  labs(x = "Simulated infections per 10,000 (median of simulations)",
       y = "Observed measles cases in 2026 (log scale)") +
  theme_minimal()

pred_vs_obs_plot
ggsave(file.path("results/cdc_states_results", "state_predicted_vs_observed.png"), pred_vs_obs_plot,
       width = 7, height = 5, dpi = 300, bg = "white")
