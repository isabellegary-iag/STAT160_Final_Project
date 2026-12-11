# Test for STAT 1560 Final Project functions

# Settings / libraries
library(testthat)
source("../project_functions.R")
set.seed(1560)

comp_names <- c("susceptible", 
                "exposed", 
                "infectious", 
                "recovered", 
                "protected")

# Tests for initial_pop
test_that("initial_pop returns a named numeric vector with all compartments", {
  pop <- initial_pop(10000, 0.9, 0.97)
  expect_type(pop, "double")
  expect_length(pop, 5)
  expect_identical(names(pop), comp_names)
  })

test_that("initial_pop compartments sum to the population size", {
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
  none <- initial_pop(10000, 0, 0.97)
  expect_equal(unname(none["protected"]), 0)
  expect_equal(unname(none["susceptible"]), 9995)
  
  perfect <- initial_pop(10000, 1, 1)
  expect_equal(unname(perfect["protected"]), 9995)
  expect_equal(unname(perfect["susceptible"]), 0)
})

test_that("initial_pop errors on invalid coverage or effectiveness", {
  expect_error(initial_pop(10000, -0.1, 0.97), "vacc_cov")
  expect_error(initial_pop(10000, 1.1, 0.97), "vacc_cov")
  expect_error(initial_pop(10000, 0.9, -0.1), "vacc_eff")
  expect_error(initial_pop(10000, 0.9, 1.5), "vacc_eff")
})

# Tests for simulate_day
test_that("simulate_day returns the correct compartments", {
  new_pop <- simulate_day(initial_pop(10000, 0.9, 0.97))
  expect_length(new_pop, 5)
  expect_identical(names(new_pop), comp_names)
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
  new_pop <- simulate_day(pop, Ro = 0)
  expect_equal(new_pop["susceptible"], pop["susceptible"])
})

test_that("simulate_day does nothing when there is no disease", {
  pop <- c(susceptible = 9000, exposed = 0, infectious = 0,
           recovered = 0, protected = 1000)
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

test_that("simulate_day matches a hand calculation when all probabilities are 1", {
  pop <- c(susceptible = 100, 
           exposed = 10, 
           infectious = 20,
           recovered = 0, 
           protected = 50)
  
  expected <- c(susceptible = 0, 
                exposed = 100, 
                infectious = 10,
                recovered = 20, 
                protected = 50)
  
  # everyone exposed becomes infectious
  # everyone infectious recovers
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





