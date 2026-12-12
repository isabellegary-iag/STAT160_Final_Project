# Using CDC data for MMR vaccination coverage and reported measles cases
# Simulations will be done with various states to determine the effects 
# of vaccination coverage 

# Settings / libraries
source("project_functions.R")
library(tidyverse)
library(knitr)
set.seed(1560)

cases <- read.csv("data/measles_cases.csv")
vacc_rates <- read.csv("data/measles_vaccines.csv")

# Cleaning the data
vacc_rates <- 
  vacc_rates %>%
  select(Location,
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
cases_long %>%
  group_by(case_year) %>%
  summarize(total_cases = sum(cases, na.rm = TRUE),
            locations_w_cases = sum(cases > 0, na.rm = TRUE),
            median_cases = median(cases, na.rm = TRUE),
            max_cases = max(cases, na.rm = TRUE),
            max_location = Location[which.max(cases)]) %>%
  kable()

# Distribution of cases
ggplot(cases_long, aes(x = cases)) +
  geom_histogram(bins = 20, fill = "steelblue", color = "white") +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 100, 1000)) +
  facet_wrap(~ case_year, ncol = 1) +
  labs(x = "Measles cases (log scale)", y = "Number of locations") +
  theme_minimal()

# States with the most cases
top_states <- cases_long %>%
  group_by(Location) %>%
  summarize(total = sum(cases, na.rm = TRUE)) %>%
  slice_max(total, n = 10)

cases_long %>%
  filter(Location %in% top_states$Location) %>%
  mutate(Location = fct_reorder(Location, cases, .fun = sum)) %>%
  ggplot(aes(x = cases, y = Location, fill = factor(case_year))) +
  geom_col() +
  scale_fill_viridis_d(option = "plasma", end = 0.9) +
  labs(x = "Measles cases", y = NULL, fill = "Year",
       title = "Locations with the most measles cases, 2024-2026") +
  theme_minimal()

# States with the least cases
low_states <- cases_long %>%
  group_by(Location) %>%
  summarize(total = sum(cases, na.rm = TRUE)) %>%
  slice_min(total, n = 10)

cases_long %>%
  filter(Location %in% low_states$Location) %>%
  mutate(Location = fct_reorder(Location, cases, .fun = sum)) %>%
  ggplot(aes(x = cases, y = Location, fill = factor(case_year))) +
  geom_col() +
  scale_fill_viridis_d(option = "plasma", end = 0.9) +
  labs(x = "Measles cases", y = NULL, fill = "Year",
       title = "Locations with the least measles cases, 2024-2026") +
  theme_minimal()

# Looking at the year 2025-2026 specifically
# Summary of 2025 - 2026 coverage
recent_vacc_rates %>%
  summarize(n_locations   = n(),
            median = median(Estimated.Percent.Vaccinated),
            min = min(Estimated.Percent.Vaccinated),
            max = max(Estimated.Percent.Vaccinated),
            n_below_95 = sum(Estimated.Percent.Vaccinated < 95),
            pct_below_95 = mean(Estimated.Percent.Vaccinated < 95) * 100) %>%
  kable(digits = 1)

# Distribution of coverage
ggplot(recent_vacc_rates, aes(x = Estimated.Percent.Vaccinated)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  geom_vline(xintercept = 95, linetype = "dashed") +
  geom_vline(xintercept = 96.2, linetype = "dotted", color = "red") +
  annotate("text", x = 95, y = Inf, label = "95% target",
           hjust = 1.1, vjust = 1.5) +
  annotate("text", x = 96.2, y = Inf, label = "Model herd\nimmunity (96.2%)",
           hjust = -0.1, vjust = 1.2, color = "red") +
  labs(x = "Estimated % vaccinated (2025-26)", y = "Number of locations") +
  theme_minimal()

# Ranking by coverage
recent_vacc_rates %>%
  mutate(Location = fct_reorder(Location, Estimated.Percent.Vaccinated)) %>%
  ggplot(aes(x = Estimated.Percent.Vaccinated, y = Location)) +
  geom_point(aes(color = Estimated.Percent.Vaccinated < 95)) +
  geom_vline(xintercept = 95, linetype = "dashed") +
  scale_color_manual(values = c("grey50", "firebrick"),
                     labels = c("95% or above", "Below 95%")) +
  labs(x = "Estimated % vaccinated (2025-26)", y = NULL, color = NULL) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 6))

# Change over time
vacc_trend <- vacc_rates %>%
  group_by(School.Year) %>%
  summarize(median_cov = median(Estimated.Percent.Vaccinated))

ggplot() +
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

# Cases compared with coverage
cases_vs_cov <- cases_long %>%
  filter(case_year == 2026) %>%
  inner_join(recent_vacc_rates, by = "Location")

ggplot(cases_vs_cov, aes(x = Estimated.Percent.Vaccinated, y = cases)) +
  geom_point() +
  geom_text(data = slice_max(cases_vs_cov, cases, n = 5),
            aes(label = Location), vjust = -0.7, size = 3) +
  geom_vline(xintercept = 95, linetype = "dashed") +
  scale_y_continuous(trans = "log1p", breaks = c(0, 1, 10, 100, 1000)) +
  labs(x = "Estimated % vaccinated (2025-26)",
       y = "Measles cases in 2025 (log scale)") +
  theme_minimal()

# Is there a statistically meaningful difference in cases
# for different vaccination rates?
corr_test <- cor.test(cases_vs_cov$Estimated.Percent.Vaccinated,
                      cases_vs_cov$cases,
                      method = "spearman")

corr_results <- data.frame(
  rho = round(unname(corr_test$estimate), 3),
  p_value = signif(corr_test$p.value, 3),
  significant = corr_test$p.value < 0.05)




########### Connecting to project_functions
# What would simulation look like given CDC vaccination rates, does
# our simplified model predict cases similar to CDC case data?

# simulate each state
state_results_file <- file.path("results", "state_sims.rds")

# IN PROGRESS