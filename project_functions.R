# Functions for STAT 1560 Final Project

# Load libraries
library(tidyverse)

#' Creating an initial population
#'
#' @description initial_pop creates an initial population divided into
#' susceptible (sus), exposed (expo), infectious (inf), recovered (rec), and
#' protected (pro) groups. The initial exposed (expo = 0), infectious
#' (inf = 5), and recovered (rec = 0) populations are constant for every
#' simulation. The susceptible and protected populations depend on
#' vaccination coverage and vaccine effectiveness.
#' @param pop_size total population size (e.g., 10000)
#' @param vacc_cov vaccination coverage, the proportion of the population
#'   vaccinated (0 to 1)
#' @param vacc_eff vaccine effectiveness, the proportion of vaccinated
#'   individuals who are protected (0 to 1)
#' @return named numeric vector with counts for susceptible, exposed, infectious, 
#' recovered, and protected of the total population
initial_pop <- function(pop_size, vacc_cov, vacc_eff){
  # Check inputs
  if (vacc_cov < 0 || vacc_cov > 1) stop("vacc_cov must be between 0 and 1")
  if (vacc_eff < 0 || vacc_eff > 1) stop("vacc_eff must be between 0 and 1")
  
  # Constant starting compartments
  expo <- 0
  inf <- 5
  rec <- 0
  
  # People remaining
  remaining <- pop_size - expo - inf - rec
  
  # Protected indivs are those that are effectively vaccinated
  pro <- round(remaining * vacc_cov * vacc_eff)
  
  # The remaining population is susceptible
  sus <- remaining - pro
  
  c(susceptible = sus,
    exposed = expo,
    infectious = inf,
    recovered = rec,
    protected = pro)
}


#' Simulating one day of transmission
#'
#' @description simulate_day calculates daily transitions between compartments
#' (susceptible -> exposed, exposed -> infectious, infectious -> recovered)
#' using binomial random sampling, then returns the updated population.
#' Protected individuals do not change compartments.
#' @param pop named numeric vector with counts for susceptible, exposed,
#'   infectious, recovered, and protected (output of initial_pop)
#' @param Ro basic reproduction number (e.g., 15)
#' @param incub_per incubation period in days (e.g., 10)
#' @param inf_per infectious period in days (e.g., 8)
#' @return named numeric vector with updated counts for susceptible, exposed,
#'   infectious, recovered, and protected
simulate_day <- function(pop, Ro = 15, incub_per = 10, inf_per = 8){
  # Check inputs
  if (Ro < 0) stop("Ro must be greater than or equal to 0")
  if (incub_per <= 0) stop("incub_per must be greater than 0")
  if (inf_per <= 0) stop("inf_per must be greater than 0")
  if (!identical(names(pop), 
                 c("susceptible", "exposed", "infectious", 
                   "recovered", "protected"))) {
    stop("pop must be a named vector with susceptible, exposed, infectious, 
         recovered, and protected")
  }
  
  # Convert time periods into daily rates
  gamma <- 1 / inf_per
  sigma <- 1 / incub_per
  beta <- Ro * gamma
  
  N <- sum(pop)
  
  # Convert these rates into daily probabilities
  lambda <- beta * pop["infectious"] / N
  p_inf <- 1 - exp(-lambda) # S -> E
  p_prog <- 1 - exp(-sigma) # E -> I
  p_rec <- 1 - exp(-gamma) # I -> R
  
  # Find the number of people moving between the compartment
  # This uses random binomial draws based on the calculated probs
  new_exp <- rbinom(1, size = pop["susceptible"], prob = p_inf)
  new_inf <- rbinom(1, size = pop["exposed"], prob = p_prog)
  new_rec <- rbinom(1, size = pop["infectious"], prob = p_rec)
  
  # update compartments
  pop["susceptible"] <- pop["susceptible"] - new_exp
  pop["exposed"] <- pop["exposed"] + new_exp - new_inf
  pop["infectious"] <- pop["infectious"] + new_inf - new_rec
  pop["recovered"] <- pop["recovered"] + new_rec
  stopifnot(!anyNA(pop))
  
  pop
}





