# Test for STAT 1560 Final Project functions

# Settings / libraries
library(testthat)
source("../project_functions.R")
set.seed(1560)

# the five compartment names in the expected order, reused in following tests
comp_names <- c("susceptible", 
                "exposed", 
                "infectious", 
                "recovered", 
                "protected")

# Tests for initial_pop
test_that("initial_pop returns a named numeric vector with all compartments", {
  pop <- initial_pop(10000, 0.9, 0.97) # run initial pop
  expect_type(pop, "double") #should be a number
  expect_length(pop, 5) # should be 5 values
  expect_identical(names(pop), comp_names) # should have exact names
  })

test_that("initial_pop compartments sum to the population size", {
  # confirm nobody is lost / added to population
  expect_equal(sum(initial_pop(10000, 0.9, 0.97)), 10000)
  expect_equal(sum(initial_pop(10000, 0.5, 0.8)), 10000)
  expect_equal(sum(initial_pop(500, 0.33, 0.91)), 500)
})

test_that("initial_pop gives the correct counts for a known case", {
  pop <- initial_pop(10000, 0.5, 0.5)
  # protected (rounded) = (10000 - 5) * 0.5 * 0.5
  expect_equal(unname(pop["protected"]), 2499)
  # susceptible = (10000-5) - protected
  expect_equal(unname(pop["susceptible"]), 7496)
})

test_that("initial_pop handles no vaccination and perfect vaccination", {
  # all individuals should be susceptible (besides exposed)
  none <- initial_pop(10000, 0, 0.97)
  expect_equal(unname(none["protected"]), 0)
  expect_equal(unname(none["susceptible"]), 9995)
  
  perfect <- initial_pop(10000, 1, 1)
  # all individuals should be protected (besides exposed)
  expect_equal(unname(perfect["protected"]), 9995)
  expect_equal(unname(perfect["susceptible"]), 0)
})

test_that("initial_pop errors on invalid inputs", {
  expect_error(initial_pop(10000, -0.1, 0.97), "vacc_cov")
  expect_error(initial_pop(10000, 1.1, 0.97), "vacc_cov")
  expect_error(initial_pop(10000, 0.9, -0.1), "vacc_eff")
  expect_error(initial_pop(10000, 0.9, 1.5), "vacc_eff")
  expect_error(initial_pop(0, 0.9, 0.5), "pop_size")
  expect_error(initial_pop(-1, 0.9, 0.5), "pop_size")
})

# Tests for simulate_day
test_that("simulate_day returns the correct compartments", {
  new_pop <- simulate_day(initial_pop(10000, 0.9, 0.97)) # use function
  expect_length(new_pop, 5) # length of vector should be 5
  expect_identical(names(new_pop), comp_names) # should have correct compartment names
})

test_that("simulate_day conserves the total population", {
  pop <- initial_pop(10000, 0.5, 0.97)
  expect_equal(sum(simulate_day(pop)), 10000)
})

test_that("simulate_day does not make changes to the protected group", {
  pop <- initial_pop(10000, 0.9, 0.97)
  expect_equal(simulate_day(pop)["protected"], pop["protected"])
})

test_that("simulate_day with Ro = 0 causes no new exposures", {
  pop <- initial_pop(10000, 0.5, 0.97)
  new_pop <- simulate_day(pop, Ro = 0) # if R0, there can be no transmission
  expect_equal(new_pop["susceptible"], pop["susceptible"]) # no one leaves the susceptible compartment
})

test_that("simulate_day does nothing when there is no disease", {
  pop <- c(susceptible = 9000, exposed = 0, infectious = 0,
           recovered = 0, protected = 1000) # if nobody exposed, cannot transmit
  expect_equal(simulate_day(pop), pop)
})

test_that("simulate_day errors on invalid parameters", {
  pop <- initial_pop(10000, 0.9, 0.97)
  expect_error(simulate_day(pop, Ro = -1), "Ro")
  expect_error(simulate_day(pop, incub_per = -1), "incub_per")
  expect_error(simulate_day(pop, incub_per = 0), "incub_per")
  expect_error(simulate_day(pop, inf_per = -1), "inf_per")
  expect_error(simulate_day(pop, inf_per = 0), "inf_per")
})

test_that("simulate_day errors on a badly named or unnamed pop", {
  # no names
  expect_error(simulate_day(c(10, 5, 5, 5, 10)), "named vector")
  # wrong names
  expect_error(simulate_day(c(S = 10, E = 5, I = 5, R = 5, P = 10)),
               "named vector")
  # right names, wrong order
  expect_error(simulate_day(c(exposed = 5, susceptible = 10, infectious = 5,
                              recovered = 5, protected = 10)), "named vector")
})

test_that("simulate_day matches a hand calculation when all probabilities are 1", {
  pop <- c(susceptible = 100, 
           exposed = 10, 
           infectious = 20,
           recovered = 0, 
           protected = 50)
  
  # with every prob equal to 1
  # S --> E (all 100)
  # E --> I (all 10)
  # I --> R (all 20)
  
  expected <- c(susceptible = 0, 
                exposed = 100, 
                infectious = 10,
                recovered = 20, 
                protected = 50)
  
  # everyone susceptible becomes exposed
  # everyone that is exposed becomes infectious
  # everyone infectious recovers
  # tiny periods make the rates VERY large
  # so prob = 1 - exp(-rate) is exactly 1
  # and rbinom() is no longer random
  expect_equal(simulate_day(pop, 
                            Ro = 15, 
                            incub_per = 1e-6, 
                            inf_per = 1e-6), expected)
})


# Tests for run_simulation
test_that("run_simulation returns correctly formatted output", {
  out <- run_simulation(10000, 0.9, 0.97, n_days = 50)
  expect_equal(class(out), "data.frame")
  expect_identical(names(out), c("day", comp_names))
  expect_equal(nrow(out), 51)
  expect_equal(out$day, 0:50)
})

test_that("run_simulation day 0 matches initial_pop", {
  out <- run_simulation(10000, 0.9, 0.97, n_days = 50)
  expect_equal(unlist(out[1, comp_names]), initial_pop(10000, 0.9, 0.97))
})

test_that("run_simulation conserves the population every day", {
  out <- run_simulation(10000, 0.5, 0.97, n_days = 100)
  expect_true(all(rowSums(out[, comp_names]) == 10000))
})

test_that("run_simulation has no missing, negative, or fractional counts", {
  set.seed(1)
  out <- run_simulation(10000, 0.5, 0.97, n_days = 100)
  counts <- as.matrix(out[, comp_names])
  expect_false(anyNA(counts))
  expect_true(all(counts >= 0))
  expect_true(all(counts == round(counts)))
})

test_that("run_simulation with perfect vaccination has no new infections", {
  out <- run_simulation(10000, 1, 1, n_days = 100)
  expect_true(all(out$susceptible == 0))
  expect_equal(sum(out[101, c("exposed", "infectious", "recovered")]), 5)
})

test_that("run_simulation errors on invalid n_days", {
  expect_error(run_simulation(10000, 0.9, 0.97, n_days = 0), "n_days")
  expect_error(run_simulation(10000, 0.9, 0.97, n_days = -10), "n_days")
  expect_error(run_simulation(10000, 0.9, 0.97, n_days = 10.5), "n_days")
})

test_that("run_simulation matches a hand calculation, if all probabilities are 1", {
  out <- run_simulation(105, 0.5, 1, n_days = 4,
                        Ro = 15, incub_per = 1e-6, inf_per = 1e-6)
  
  expected <- data.frame(
    day         = 0:4,
    susceptible = c(50,  0,  0,  0,  0),
    exposed     = c( 0, 50,  0,  0,  0),
    infectious  = c( 5,  0, 50,  0,  0),
    recovered   = c( 0,  5,  5, 55, 55),
    protected   = c(50, 50, 50, 50, 50))
  
  expect_equal(out, expected)
})


# Tests for run_many_sims
test_that("run_many_sims returns correctly formatted output", {
  out <- run_many_sims(5, 10000, 0.9, 0.97, n_days = 50)
  expect_s3_class(out, "data.frame")
  expect_identical(names(out),
                   c("sim", "vacc_cov", "vacc_eff", "day", comp_names))
  # 5 simulations x 51 days (day 0 to 50)
  expect_equal(nrow(out), 5 * 51)
})

test_that("run_many_sims labels each simulation and scenario correctly", {
  out <- run_many_sims(5, 10000, 0.9, 0.97, n_days = 50)
  # simulations are numbered 1 to n_sims
  expect_equal(sort(unique(out$sim)), 1:5)
  # each simulation has one row per day
  expect_true(all(table(out$sim) == 51))
  # every row is labeled with the scenario
  expect_true(all(out$vacc_cov == 0.9))
  expect_true(all(out$vacc_eff == 0.97))
})

test_that("run_many_sims starts every simulation from the same population", {
  out <- run_many_sims(5, 10000, 0.9, 0.97, n_days = 50)
  day0 <- out[out$day == 0, comp_names]
  # all 5 day-0 rows are identical
  expect_equal(nrow(unique(day0)), 1)
  expect_equal(unlist(day0[1, ]), initial_pop(10000, 0.9, 0.97))
})

test_that("run_many_sims conserves the population in every row", {
  out <- run_many_sims(5, 10000, 0.5, 0.97, n_days = 50)
  expect_true(all(rowSums(out[, comp_names]) == 10000))
})

test_that("run_many_sims produces different outbreaks across simulations", {
  # with no vaccination, every run has a large outbreak, so identical
  # results would mean the runs aren't random
  out <- run_many_sims(5, 10000, 0, 0.97, n_days = 100)
  final_recovered <- out$recovered[out$day == 100]
  expect_gt(length(unique(final_recovered)), 1)
})

test_that("run_many_sims is reproducible with a seed", {
  set.seed(123)
  run1 <- run_many_sims(3, 10000, 0.5, 0.97, n_days = 30)
  set.seed(123)
  run2 <- run_many_sims(3, 10000, 0.5, 0.97, n_days = 30)
  expect_equal(run1, run2)
})

test_that("run_many_sims works with a single simulation", {
  out <- run_many_sims(1, 10000, 0.9, 0.97, n_days = 50)
  expect_equal(nrow(out), 51)
  expect_true(all(out$sim == 1))
})

test_that("run_many_sims matches a hand calculation, if all probabilities are 1", {
  # Starting population from initial_pop(105, 0.5, 1):
  #   105 - 5 infectious = 100 remaining
  #   protected   = 100 * 0.5 * 1 = 50
  #   susceptible = 100 - 50      = 50
  #
  # Tiny periods (1e-6 days) make every transition probability exactly 1,
  # so there is no randomness
  #   Day 1: all 50 S exposed, all 5 I recover
  #   Day 2: no one infectious, so no new exposures; all 50 E become I
  #   Day 3: all 50 I recover
  #   Day 4: nothing left to happen
  one_sim <- data.frame(
    day         = 0:4,
    susceptible = c(50,  0,  0,  0,  0),
    exposed     = c( 0, 50,  0,  0,  0),
    infectious  = c( 5,  0, 50,  0,  0),
    recovered   = c( 0,  5,  5, 55, 55),
    protected   = c(50, 50, 50, 50, 50))
  
  out <- run_many_sims(n_sims = 3, 
                       pop_size = 105, 
                       vacc_cov = 0.5, 
                       vacc_eff = 1, 
                       n_days = 4,
                       Ro = 15, 
                       incub_per = 1e-6, 
                       inf_per = 1e-6)
  
  # with no randomness, all 3 simulations should match the hand calculation
  for (s in 1:3) {
    this_sim <- out %>%
      filter(sim == s) %>%
      dplyr::select(day, susceptible, exposed, infectious, recovered, protected)
    expect_equal(this_sim, one_sim)
  }
})

test_that("run_many_sims errors on invalid n_sims", {
  expect_error(run_many_sims(0, 10000, 0.9, 0.97, n_days = 10), "n_sims")
  expect_error(run_many_sims(-2, 10000, 0.9, 0.97, n_days = 10), "n_sims")
  expect_error(run_many_sims(2.5, 10000, 0.9, 0.97, n_days = 10), "n_sims")
})

test_that("run_many_sims stops on invalid inputs on to the other functions' checks", {
  expect_error(run_many_sims(2, 10000, 1.5, 0.97, n_days = 10), "vacc_cov")
  expect_error(run_many_sims(2, 10000, 0.9, 0.97, n_days = 0), "n_days")
  expect_error(run_many_sims(2, 10000, 0.9, 0.97, n_days = 10, Ro = -1), "Ro")
})


# Tests for summarize_sims
test_that("summarize_sims returns one row per simulation with the correct columns", {
  sims <- run_many_sims(5, 10000, 0.9, 0.97, n_days = 30)
  out <- summarize_sims(sims)
  expect_equal(nrow(out), 5)
  expect_identical(names(out), c("vacc_cov", "vacc_eff", "sim", "final_size",
                                 "peak_inf", "peak_day", "end_day", "ongoing"))
})

test_that("summarize_sims keeps scenarios with the same sim numbers separate", {
  # both scenarios have sims 1 to 3, so checking for grouping by scenario
  sims <- bind_rows(run_many_sims(3, 10000, 0.8, 0.97, n_days = 30),
                    run_many_sims(3, 10000, 0.9, 0.97, n_days = 30))
  out <- summarize_sims(sims)
  expect_equal(nrow(out), 6)
  expect_equal(sort(out$vacc_cov), c(0.8, 0.8, 0.8, 0.9, 0.9, 0.9))
})

test_that("summarize_sims matches a hand calculation, if all probabilities are 1", {
  # same as the run_simulation test:
  # day:        0   1   2   3   4
  # exposed:    0  50   0   0   0
  # infectious: 5   0  50   0   0
  # recovered:  0   5   5  55  55
  sims <- run_many_sims(2, 105, 0.5, 1, n_days = 4,
                        Ro = 15, incub_per = 1e-6, inf_per = 1e-6)
  out <- summarize_sims(sims)
  expect_equal(out$final_size, c(55, 55))  # 50 susceptible + 5 initial
  expect_equal(out$peak_inf, c(50, 50)) # on day 2
  expect_equal(out$peak_day, c(2, 2))
  expect_equal(out$end_day, c(2, 2)) # last day with E or I > 0
  expect_equal(out$ongoing, c(FALSE, FALSE))
})

test_that("summarize_sims works on a hand made data frame", {
  # sim 1 is still growing at the end; sim 2 dies out on day 2
  sims <- data.frame(
    vacc_cov   = 0.9, vacc_eff = 0.97,
    sim        = rep(1:2, each = 4),
    day        = rep(0:3, times = 2),
    exposed    = c(0, 2, 3, 1,   0, 0, 0, 0),
    infectious = c(5, 4, 5, 6,   5, 3, 0, 0),
    recovered  = c(0, 1, 2, 3,   0, 2, 5, 5))
  out <- summarize_sims(sims)
  expect_equal(out$final_size, c(10, 5))
  expect_equal(out$peak_inf, c(6, 5))
  expect_equal(out$peak_day, c(3, 0))
  expect_equal(out$end_day, c(3, 1))
  expect_equal(out$ongoing, c(TRUE, FALSE))
})

test_that("summarize_sims gives sensible values", {
  out <- summarize_sims(run_many_sims(10, 10000, 0.5, 0.97, n_days = 100))
  # every outbreak includes at least the 5 initial cases
  expect_true(all(out$final_size >= 5))
  expect_true(all(out$peak_inf >= 5))
  # the peak can't exceed the total number ever infected
  expect_true(all(out$peak_inf <= out$final_size))
  # days fall inside the simulation, and the peak comes before the end
  expect_true(all(out$peak_day >= 0 & out$peak_day <= 100))
  expect_true(all(out$end_day <= 100))
  expect_true(all(out$peak_day <= out$end_day))
})

test_that("summarize_sims marks an outbreak cut off early as ongoing", {
  # with no vaccination and R0 = 15, an outbreak can't finish in 5 days
  out <- summarize_sims(run_many_sims(1, 10000, 0, 0.97, n_days = 5))
  expect_true(out$ongoing)
})


