# Analysis for STAT 1560 Final Project

# Settings / libraries
source("project_functions.R")
set.seed(1560)


pop_size  <- 10000
vacc_eff  <- 0.97
Ro        <- 15
coverages <- c(0.70, 0.80, 0.85, 0.90, 0.95, 0.98)

if (file.exists("results/scenarios.rds")) {
  scenarios <- readRDS("scenarios.rds")
} else {
  scenarios <- lapply(coverages, function(cov) {
    run_many_sims(n_sims = 500, 
                  pop_size = pop_size, 
                  vacc_cov = cov,
                  vacc_eff = vacc_eff, 
                  n_days = 365, 
                  Ro = Ro)
  }) %>%
    bind_rows()
  saveRDS(scenarios, "results/scenarios.rds")
}

# Adding additional columns
scenarios <- scenarios %>%
  mutate(cumulative = exposed + infectious + recovered,
         week = day / 7,
         coverage = factor(paste0(vacc_cov * 100, "%"),
                           levels = paste0(sort(unique(vacc_cov)) * 100, "%")))


sim_summary <- summarize_sims(scenarios) %>%
  mutate(coverage = factor(paste0(vacc_cov * 100, "%"),
                           levels = paste0(sort(unique(vacc_cov)) * 100, "%")))



