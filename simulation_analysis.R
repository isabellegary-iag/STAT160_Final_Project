# Analysis for STAT 1560 Final Project

# Settings / libraries
source("project_functions.R")
set.seed(1560)


pop_size  <- 10000
vaccine_eff  <- 0.97 # effectiveness of two dose measles vaccine
Ro        <- 15 # Ro for measles
incubation_period <- 10 # incubation period for measles 
infectious_period <- 8 # infectious period for measles
n_sims    <- 500
n_days    <- 365 # one year 
coverages <- c(0.70, 0.80, 0.85, 0.90, 0.95, 0.98) # vaccination coverages of interest
# Define what is considered a major outbreak
# 10x the initial cases (10 * 5)
# "Large outbreaks" with 50 or more cases
major_threshold <- 50

# Define coverage needed for herd immunity
herd_cov <- (1 - 1 / Ro) / vaccine_eff

if (file.exists("results/scenarios.rds")) {
  scenarios <- readRDS("results/scenarios.rds")
} else {
  scenarios <- lapply(coverages, function(cov) {
    run_many_sims(n_sims = n_sims, 
                  pop_size = pop_size, 
                  vacc_cov = cov,
                  vacc_eff = vaccine_eff, 
                  n_days = n_days, 
                  Ro = Ro,
                  incub_per = incubation_period,
                  inf_per = infectious_period)
  }) %>%
    bind_rows()
  saveRDS(scenarios, "results/scenarios.rds")
}

# Adding additional columns
# coverage labels (e.g., 0.9 -> "90%"), ordered from lowest to highest
cov_levels <- paste0(sort(unique(scenarios$vacc_cov)) * 100, "%")

scenarios <- scenarios %>%
  mutate(cumulative = exposed + infectious + recovered,
         week = day / 7,
         coverage = factor(paste0(vacc_cov * 100, "%"), levels = cov_levels))

# one row per simulation
sim_summary <- summarize_sims(scenarios) %>%
  mutate(coverage = factor(paste0(vacc_cov * 100, "%"), levels = cov_levels))


# Summary table
# one row per coverage level
scenario_summary <- sim_summary %>%
  group_by(vacc_cov, coverage) %>%
  summarize(
    # effective reproduction number at the start of the outbreak
    Re               = Ro * unname(initial_pop(pop_size, first(vacc_cov), 
                                               vaccine_eff)["susceptible"]) / pop_size,
    median_size      = median(final_size),
    q25_size         = unname(quantile(final_size, 0.25)),
    q75_size         = unname(quantile(final_size, 0.75)),
    p_major          = mean(final_size > major_threshold),
    se_major         = sqrt(p_major * (1 - p_major) / n()),
    median_peak      = median(peak_inf),
    median_peak_week = median(peak_day) / 7,
    p_ongoing        = mean(ongoing),
    .groups = "drop"
  )

summary_table <- scenario_summary %>%
  transmute(`Coverage` = coverage,
            `Effective R` = round(Re, 2),
            `Median infections (IQR)` = paste0(round(median_size), " (",
                                               round(q25_size), "-",
                                               round(q75_size), ")"),
            `P(major outbreak)` = round(p_major, 3),
            `Median peak infectious` = median_peak,
            `Median peak week` = round(median_peak_week, 1),
            `P(ongoing at day 365)` = round(p_ongoing, 3))

knitr::kable(summary_table)
write_csv(summary_table, file.path("results", "summary_table.csv"))

# Plots
# sample of individual runs to draw as thin lines (all runs is too crowded)
sims_shown <- scenarios %>%
  filter(sim <= 30)

# 1. cumulative infections over time
cumulative_means <- scenarios %>%
  group_by(coverage, week) %>%
  summarize(cumulative = mean(cumulative), .groups = "drop")

cumulative_plot <- ggplot() +
  geom_line(data = sims_shown,
            aes(x = week, y = cumulative, color = coverage,
                group = interaction(coverage, sim)),
            alpha = 0.15, linewidth = 0.3) +
  geom_line(data = cumulative_means,
            aes(x = week, y = cumulative, color = coverage),
            linewidth = 1.2) +
  scale_color_viridis_d(option = "plasma", end = 0.9) +
  labs(x = "Week since first measles introduction",
       y = "Cumulative measles infections",
       color = "Vaccination coverage") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(linetype = "dotted"),
        legend.position = "bottom")

cumulative_plot
ggsave(file.path("results", "cumulative_infections.png"), cumulative_plot,
       width = 8, height = 5, dpi = 300, bg = "white")


# 2. epidemic curves (number infectious over time)
infectious_means <- scenarios %>%
  group_by(coverage, week) %>%
  summarize(infectious = mean(infectious), .groups = "drop")

epi_plot <- ggplot() +
  geom_line(data = sims_shown,
            aes(x = week, y = infectious, color = coverage, group = sim),
            alpha = 0.15, linewidth = 0.3) +
  geom_line(data = infectious_means,
            aes(x = week, y = infectious, color = coverage),
            linewidth = 1.1) +
  # each panel gets its own y-axis so small outbreaks are still visible
  facet_wrap(~ coverage, scales = "free_y",
             labeller = as_labeller(function(x) paste("Coverage =", x))) +
  scale_color_viridis_d(option = "plasma", end = 0.9) +
  labs(x = "Week since first measles introduction",
       y = "Number infectious") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        legend.position = "none")

epi_plot
ggsave(file.path("results", "epidemic_curves.png"), epi_plot,
       width = 9, height = 5, dpi = 300, bg = "white")


# 3. distribution of final outbreak size
size_plot <- ggplot(sim_summary, aes(x = coverage, y = final_size, color = coverage)) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.2, size = 0.8) +
  geom_boxplot(outlier.shape = NA, fill = NA, color = "black", width = 0.5) +
  scale_y_log10() +
  scale_color_viridis_d(option = "plasma", end = 0.9) +
  labs(x = "Vaccination coverage",
       y = "Total infections (log scale)") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        legend.position = "none")

size_plot
ggsave(file.path("results", "final_size.png"), size_plot,
       width = 7, height = 5, dpi = 300, bg = "white")


# 4. probability of a major outbreak
major_plot <- ggplot(scenario_summary, aes(x = vacc_cov * 100, y = p_major)) +
  geom_line() +
  geom_point(size = 2) +
  # 95% confidence intervals, kept between 0 and 1
  geom_errorbar(aes(ymin = pmax(p_major - 1.96 * se_major, 0),
                    ymax = pmin(p_major + 1.96 * se_major, 1)),
                width = 0.5) +
  geom_vline(xintercept = herd_cov * 100, linetype = "dashed") +
  annotate("text", x = herd_cov * 100, y = 0.3, hjust = 1.05,
           label = paste0("Herd immunity\nthreshold (",
                          round(herd_cov * 100, 1), "%)")) +
  scale_x_continuous(breaks = coverages * 100) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Vaccination coverage (%)",
       y = "Probability of a major outbreak") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())

major_plot
ggsave(file.path("results", "major_outbreak.png"), major_plot,
       width = 7, height = 5, dpi = 300, bg = "white")
