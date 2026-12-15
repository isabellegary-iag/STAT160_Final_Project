# STAT160_Final_Project: Vaccination Coverage and Measles Outbreak Risk

## Project Overview

### Background

Measles is a highly contagious infectious disease. Approximately 95% of a population must be immune to prevent sustained spread. In November 2026, the U.S. lost its measles elimination status, following months of continuous transmission amid declining childhood vaccination rates.

**Research Question:** How does MMR vaccination coverage affect the size and likelihood of measles outbreaks, and how well does a coverage-based simulation model explain the measles cases reported across U.S. states?

### Methods

1)  Simulation model: a stochastic SEIRV model of measles transmission will be built with a set of tested R functions

2)  Coverage scenarios: outbreaks will be simulated using the SEIRV model for six vaccination coverage levels (70-98%) to investigate how coverage affects outbreak size and timing

3)  Comparison with CDC data: state kindergarten MMR coverage and reported measles cases are explored and compared with simulations based on each state's respective 2025-2026 coverage data

## Repository structure

```         
STAT1560_Final_Project/
├── README.md
├── project_functions.R      # simulation functions
├── project_analysis.R       # vaccination coverage scenarios (simulation only)
├── cdc_data_analysis.R      # CDC data analysis + state-by-state simulations
├── tests/
│   └── test_project.R       # tests for project_functions.R
├── data/                    # CDC data (see "Data")
│   ├── measles_cases.csv
│   └── measles_vaccines.csv
└── results/                 # created automatically; all saved tables and plots
│   ├── sims/               # results from project_analysis.R
│   └── cdc_states_results/ # results from cdc_data_analysis.R
```

## Files

`project_functions.R`: Contains the five functions that make up the simulation model. Load in analysis files with `source("project_functions.R")`.

| Function | Purpose |
|----|----|
| `initial_pop()` | Creates the starting population by splitting `pop_size` people into the five compartments, with 5 initial infectious cases and the number protected set by vaccination coverage × vaccine effectiveness. |
| `simulate_day()` | Advances the outbreak by one day, using random binomial draws to decide how many people move from susceptible to exposed, exposed to infectious, and infectious to recovered. |
| `run_simulation()` | Simulates one complete outbreak by creating the starting population and calling `simulate_day()` once for each day, returning the daily counts for every compartment. |
| `run_many_sims()` | Repeats `run_simulation()` many times for the same vaccination scenario to capture random variation between outbreaks, combining all runs into one data frame labeled by simulation number and scenario. |
| `summarize_sims()` | Reduces each simulated outbreak to one row of outcomes (final size, peak number infectious, peak day, end day, and whether it was still ongoing) for comparing outbreaks across scenarios. |

`tests/test_project.R`: Contains the tests for all functions in `project_functions.R` . The tests check for:

- **Output format:** correct names, columns, and number of rows.

- **Properties that must always hold:** the population total never changes, counts are never negative or missing, susceptible never increases, and the protected group never changes.

- **Edge cases:** no vaccination, perfect vaccination, R₀ = 0, and no disease present.

- **Hand calculations:** with every transition probability set to 1, the simulation is no longer random, so exact results can be worked out by hand and compared.

- **Input checks:** invalid inputs (e.g., coverage or effectiveness not between 0-1, an invalid infectious or incubation period, a non-whole number of days or simulations) stop with a clear error.

`project_analysis.R`: Runs 500 simulations at each of six coverage levels (70, 80, 85, 90, 95, 98%), then produces a summary table and four figures comparing the scenarios.

`cdc_data_analysis.R`: Cleans and explores the CDC vaccination coverage and measles case data, tests the relationship between coverage and reported cases, and simulates everys state using its own 2025-26 coverage to compared predicted with observed cases.

## Required Packages

The following packages are required: tidyverse, knitr, testthat

Install once (libraries are loaded in the files automatically):

```         
install.packages(c("tidyverse", "knitr", "testthat"))
```

## Data

Data is stored in `data/`

All data are from the CDC's measles data page: <https://www.cdc.gov/measles/data-research/>. The data include confirmed measles cases reported to the CDC as of December 11, 2026.

The data files are not included in this repository. To get them:

1.  **Vaccination coverage:** Under *MMR vaccine coverage for kindergarteners by school year (2009–2026)*, download the CSV file and save it as `data/measles_vaccines.csv`.

2.  **Measles cases:** Under *Map of measles cases among U.S. residents*, download the CSV file and save it as `data/measles_cases.csv`.

| File | Columns used |
|----|----|
| `measles_vaccines.csv` | `Location`, `School.Year`, `Estimated.Percent.Vaccinated`, `Population.Size` (number of kindergarteners), `Percent.Surveyed`, `Category` |
| `measles_cases.csv` | `Location`, `X2024`, `X2025`, `X2026` (reported cases per year) |

## Steps to use the code

After opening the project folder in RStudio and setting working directory,

1)  Run the tests - all tests should pass

2)  Run the coverage scenarios - source("project_analysis.R")

3)  Run the CDC data analysis - source("cdc_data_analysis.R")

To rerun the simulations (for example, after changing a setting), delete `results/sims/scenarios.rds` or `results/cdc_states_results/state_sims.rds`. Otherwise, the saved results are loaded and the settings are not updated. All random draws use a set seed (`set.seed(1560)`).

## Model decisions and assumptions

### Compartments

| Compartment     | Meaning                                         |
|-----------------|-------------------------------------------------|
| Susceptible (S) | Can be infected                                 |
| Exposed (E)     | Infected but not yet infectious (latent period) |
| Infectious (I)  | Can infect others                               |
| Recovered (R)   | Recovered and immune                            |
| Protected (V)   | Effectively vaccinated (cannot be infected)     |

People move in one direction only: **S → E → I → R**. Protected individuals never change compartments.

### Parameters

| Parameter | Value | Notes |
|----|----|----|
| Population size | 10,000 | Approximately one community |
| Basic reproduction number (R₀) | 15 | Measles R₀ is typically 12–18 |
| Incubation period | 10 days | Average time from infection to becoming infectious |
| Infectious period | 8 days | Average time infectious |
| Vaccine effectiveness | 97% | Two doses of MMR |
| Initial cases | E = 0, I = 5, R = 0 | Need starting infections for outbreak to be modeled |
| Simulation length | 365 days |  |
| Simulations per scenario | 500 (coverage scenarios), 100 (each state) |  |

### Decisions

- **Starting with 5 infectious people (E = 0, I = 5, R = 0).** By starting with several exposure cases instead of one, we reduce the chance that an outbreak dies out immediately by chance. 5 cases is relatively small compared to the total population.

- **Converting periods to daily rates.** Recovery rate γ = 1 / infectious period; progression rate σ = 1 / incubation period; transmission rate β = R₀ × γ.

- **Force of infection.** Each susceptible person's daily rate of infection is λ = β × I / N (assuming everyone mixes equally with everyone else), where N is the total population size and I is infected individuals.

- **Rates to probabilities.** Each daily rate is converted to a probability with p = 1 − e\^(−rate). This probability is always between 0 and 1.

- **Random transitions.** The number of people moving between compartments each day is drawn with `rbinom()`. All three draws use the counts from the start of the day, so no one moves through two compartments in one day.

- **Herd immunity threshold.** More than 1 − 1/R₀ ≈ 93.3% of people must be protected. With a 97% effective vaccine, that requires about 93.3% / 0.97 ≈ 96.2% coverage.

- **Cumulative infections = exposed + infectious + recovered.** Since no one returns to susceptible, everyone ever infected is in one of these three compartments.

- **Major outbreak = more than 50 infections.** This matches CDC's description of large measles outbreaks as those with 50 or more cases (Mathis et al., 2025), and is ten times the number of initial cases.

- **Population of 10,000 for every state.** Each state is simulated as a community of 10,000 people with that state's kindergarten coverage, rather than its full population. Using the same population size for every state allows comparison with only coverage differing between states. Additionally, when outbreaks do occur, they typically occur in smaller subset communities (rather than full state population).

### Assumptions and limitations

- **Everyone mixes equally** - this model does not account for difference in age, geography, or social networks of interaction

- **Closed population:** - this model does not account for births, deaths, or migration during the simulation, and no new cases are imported after day 0

- **No public health response** - measures such as isolation, quarantine, or outbreak vaccination campaigns are not accounted for by this model

- **Kindergarten coverage stands in for population immunity.** - the kindergarten coverage is a rough approximation, but cannot fully represent the immunity of the whole population, considering most adults are immune from vaccination or past infection

### Output files

All outputs are saved to `results/`

**From `project_analysis.R`:** Saved to `results/sims`

| File | Contents |
|----|----|
| `scenarios.rds` | Daily counts for all 3,000 (6 coverage levels \* 500 simulations per coverage level) simulated outbreaks |
| `summary_table.csv` | Outcomes for each coverage level |
| `cumulative_infections.png` | Cumulative infections over time by coverage |
| `epidemic_curves.png` | Number infectious over time, one panel per coverage level |
| `final_size.png` | Distribution of final outbreak size (log scale) |
| `major_outbreak.png` | Probability of a major outbreak by coverage, with the herd immunity threshold |

**From `cdc_data_analysis.R`:** Saved to `results/cdc_states_results`

| File | Contents |
|----|----|
| `cdc_case_summary_by_year.csv` | Total cases, locations with cases, and the location with the most cases, by year |
| `cdc_coverage_summary_2025_26.csv` | Summary of 2025–26 coverage across locations |
| `cdc_corr_coverage_vs_cases.csv` | Spearman correlation: coverage vs. 2026 cases |
| `cdc_cases_distribution.png` | Distribution of reported cases per location, 2024–2026 |
| `cdc_top_states.png`, `cdc_low_states.png` | Locations with the most and fewest cases |
| `cdc_coverage_distribution.png` | Distribution of 2025–26 coverage |
| `cdc_coverage_ranking.png` | Locations ranked by 2025–26 coverage |
| `cdc_coverage_trend.png` | Coverage over time by school year |
| `cdc_cases_vs_coverage.png` | 2026 cases vs. 2025–26 coverage |
| `state_sims.rds` | Simulation outcomes for every state |
| `state_predicted_vs_observed.csv` | Each state's coverage, simulated outbreak size, and observed 2026 cases |
| `state_corr_predicted_vs_observed.csv` | Spearman correlation: simulated vs. observed |
| `state_predicted_vs_observed.png` | Simulated outbreak size vs. observed 2026 cases |

## Results

### Simulation: what happens as vaccination coverage rises

| Coverage | Effective R | Median infections (IQR) | P(major outbreak) |
|----------|-------------|-------------------------|-------------------|
| 70%      | 4.81        | 3193 (3190–3197)        | 1.00              |
| 80%      | 3.36        | 2174 (2166–2182)        | 1.00              |
| 85%      | 2.63        | 1628 (1615–1639)        | 1.00              |
| 90%      | 1.90        | 1026 (1003–1048)        | 0.96              |
| 95%      | 1.18        | 221 (36–310)            | 0.72              |
| 98%      | 0.74        | 14 (9–26)               | 0.09              |

*500 simulations per coverage level in a population of 10,000. Full results, including peak size and timing, are in `results/sims/summary_table.csv`.*

- **Higher coverage means smaller, slower outbreaks.** Median outbreak size falls from about 3,200 infections at 70% coverage to about 1,000 at 90%, and the peak comes later and is lower.
- **The biggest change is between 95% and 98% coverage.** The effective R drops below 1 and coverage crosses the model's herd immunity threshold (96.2%). The probability of a major outbreak falls from 0.72 to 0.09.
- **Near the threshold, outbreaks grow slowly.** At 95% coverage, 42% of outbreaks were still ongoing after a year.

### Comparing the model with state-level case data

- In 2025–26, 39 of 50 locations had kindergarten MMR coverage below 95%, so most states fall in the range where the model predicts a high probability of a major outbreak. (`results/cdc_states_results/cdc_coverage_summary_2025_26.csv)`
- Simulated outbreak size was only weakly and not significantly correlated with reported 2026 cases (Spearman's ρ = 0.21, p = 0.14). The relationship was in the expected direction, but state-level coverage alone did not reliably predict where cases occurred. (`results/cdc_states_results/state_corr_predicted_vs_observed.csv`)
- The model also predicted much larger outbreaks than were reported. This is expected because the model assumes that everyone in the population mixes equally. Additionally, the model assumes there is no public health response besides vaccination, and real outbreaks are concentrated in under-vaccinated smaller communties that statewide averages can hide.

## Sources

Data: In "Data" section of this report. All data from <https://www.cdc.gov/measles/data-research/>.

Measles Information:

<https://www.cdc.gov/measles/about/questions.html>

<https://www.who.int/news-room/fact-sheets/detail/measles>

SEIRV Model Information:

<https://www.cdc.gov/cfa-modeling-and-forecasting/about/explainer-transmission-models.html#cdc_data_surveillance_section_2-compartmental-models>

<https://plus.maths.org/maths-minute-r0-and-herd-immunity>
