# Functions for STAT 1560 Final Project

# Load libraries
library(tidyverse)

#' Creating an initial population
#'
#' @description initial_pop creates an initial population divided into
#' susceptible (sus), exposed (expo), infectious (inf), recovered (rec), and
#' protected (pro) groups. The initial exposed (expo = 0), infectious
#' (inf = 5), and recovered (rec = 0) populations are constant for every
#' simulation. The susceptible and vaccinated populations depend on
#' vaccination coverage and vaccine effectiveness.
#' @param pop_size total population size (e.g., 10000)
#' @param vacc_cov vaccination coverage, the proportion of the population
#'   vaccinated (0 to 1)
#' @param vacc_eff vaccine effectiveness, the proportion of vaccinated
#'   individuals who are protected (0 to 1)
#' @return named numeric vector with counts for sus, expo, inf, rec, and pro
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


#' Creating an initial population
#'
#' @description .
#' @param _ .
#' @param _ .
#' @return .
simulate_day <- function(repr_num, incub_per, inf_per){
  
}





