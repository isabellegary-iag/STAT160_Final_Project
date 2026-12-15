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
  if (pop_size <=0) stop("pop_size must be greater than 0")
  
  # Constant starting compartments
  expo <- 0 # nobody exposed
  inf <- 5 # 5 infectious people (to start the outbreak)
  rec <- 0 # nobody starts recovered
  
  # People remaining outside of the defined starting components
  remaining <- pop_size - expo - inf - rec
  
  # Protected indivs are those that are effectively vaccinated
  # remaining * coverage = number vaccinated
  # * effectiveness = number actually protected
  # round() makes it a whole number of people
  pro <- round(remaining * vacc_cov * vacc_eff)
  
  # The remaining population is susceptible
  sus <- remaining - pro
  
  # Combine the five counts into one vector; add names to each value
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
  if (Ro < 0) stop("Ro must be greater than or equal to 0") # Ro can be 0 (no transmission) but not negative)
  if (incub_per <= 0) stop("incub_per must be greater than 0")
  if (inf_per <= 0) stop("inf_per must be greater than 0")
  if (!identical(names(pop), 
                 c("susceptible", "exposed", "infectious", 
                   "recovered", "protected"))) {
    stop("pop must be a named vector with susceptible, exposed, infectious, recovered, and protected")
  }
  
  # Convert time periods into daily rates
  gamma <- 1 / inf_per # recovery rate 
  sigma <- 1 / incub_per # progression rate
  beta <- Ro * gamma # transmission rate
  
  N <- sum(pop) # total population size (sum of all 5 compartments)
  
  # Convert these rates into daily probabilities
  lambda <- beta * pop["infectious"] / N # lamda - rate at which one sus person gets infected per day
  # beta - number of contacts to spread measles
  # I / N - fraction of the population that is infectious
  # change of no event is e^(-rate)
  # chance of at least one event is p = 1 - e^(-rate)
  p_inf <- 1 - exp(-lambda) # S -> E
  p_prog <- 1 - exp(-sigma) # E -> I
  p_rec <- 1 - exp(-gamma) # I -> R
  
  # Find the number of people moving between the compartment
  # This uses random binomial draws based on the calculated probs
  # rbinom(n, size, prob)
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

#' Simulating one outbreak
#'
#' @description run_simulation creates an initial population and repeatedly
#' calls simulate_day to simulate a measles outbreak over a set number of days
#' @param pop_size total population size (e.g., 10000)
#' @param vacc_cov vaccination coverage (0 to 1)
#' @param vacc_eff vaccine effectiveness (0 to 1)
#' @param n_days number of days to simulate. n_days must be a positive, whole
#' number
#' @param Ro basic reproduction number (default 15)
#' @param incub_per incubation period in days (default 10)
#' @param inf_per infectious period in days (default 8)
#' @return a dataframe with one row per day (day 0 to n_days). 
#' Columns are day, susceptible, exposed, infectious, recovered, and protected
run_simulation <- function(pop_size, vacc_cov, vacc_eff, n_days, Ro = 15, 
                           incub_per = 10, inf_per = 8){
  # Check inputs
  if (n_days < 1 || n_days != round(n_days)) {
    stop("n_days must be a positive whole number")
  }
  # will error if invalid inputs to initial_pop or simulate_day
  # (so don't need to add additional stop here)
  
  # create the starting population on day 0 
  pop <- initial_pop(pop_size, vacc_cov, vacc_eff)
  
  # preallocation of a matrix that will be used to store each day's counts
  # in this matrix, row 1 is day 0
  # fill each cell with a numeric missing value as a placeholder
  results <- matrix(NA_real_, 
                    nrow = n_days + 1, # one row per day, plus 1 for day 0
                    ncol = length(pop), # make enough columns for the pop vector
                    dimnames = list(NULL, names(pop))) # name cols
  
  # store day 0 in the matrix
  results[1, ] <- pop
  
  # Simulate each day from 1 to the number of days defined in function
  for (x in 1:n_days) {
    # use the simulate_day function to return a new population vector
    pop <- simulate_day(pop, Ro, incub_per, inf_per)
    # update matrix row-by-row for each simulated day
    results[x + 1, ] <- pop
  }
  
  results %>%
    # convert into data frame
    as.data.frame() %>%
    # add a first column for days
    mutate(day = 0:n_days, .before = 1)
}



#' Running many simulations of one vaccination scenario
#'
#' @description run_many_sims runs run_simulation repeatedly for the same
#' vaccination scenario to account for random variation between outbreaks,
#' then combines all runs into a single data frame.
#' @param n_sims number of simulations to run. n_sims must be a positive,
#'   whole number
#' @param pop_size total population size (e.g., 10000)
#' @param vacc_cov vaccination coverage (0 to 1)
#' @param vacc_eff vaccine effectiveness (0 to 1)
#' @param n_days number of days to simulate. n_days must be a positive, whole
#'   number
#' @param Ro basic reproduction number (default 15)
#' @param incub_per incubation period in days (default 10)
#' @param inf_per infectious period in days (default 8)
#' @return a data frame with n_sims * (n_days + 1) rows. Columns are sim,
#'   vacc_cov, vacc_eff, day, susceptible, exposed, infectious, recovered,
#'   and protected
run_many_sims <- function(n_sims, pop_size, vacc_cov, vacc_eff, n_days,
                          Ro = 15, incub_per = 10, inf_per = 8){
  # Check inputs
  if (n_sims < 1 || n_sims != round(n_sims)) {
    stop("n_sims must be a positive whole number")
  }
  
  # lapply returns a list with one data frame per simulation
  # each r = 1, 2, ..., n_sims and collects the results in a list
  sims <- lapply(1:n_sims, function(r) {
    # one full outbreak
    run_simulation(pop_size, vacc_cov, vacc_eff, n_days,
                   Ro, incub_per, inf_per) %>%
      # add a column labeled with simulation number (r)
      mutate(sim = r, .before = 1)
  })
  
  # combine all simulations and label them with the scenario
  # bind rows - stacks the lists of data frames into one data frame
  # mutate - add cov and eff to every row
  bind_rows(sims) %>%
    mutate(vacc_cov = vacc_cov, vacc_eff = vacc_eff, .after = sim)
}


#' Summarizing each simulation
#'
#' @description summarize_sims reduces each simulated outbreak to a single row
#' of outcome measures: the final number of infections (individuals ever in
#' the exposed, infectious, or recovered compartments, including the 5 initial
#' cases), the maximum number of infectious individuals, the day the peak
#' occurred, the last day with any exposed or infectious individuals, and
#' whether the outbreak was still ongoing (any exposed or infectious
#' individuals) at the end of the simulation.
#' @param sims data frame of simulation results (output of run_many_sims,
#'   can be several scenarios combined)
#' @return a data frame with one row per simulation per scenario. Columns are
#'   vacc_cov, vacc_eff, sim, final_size, peak_inf, peak_day, end_day,
#'   and ongoing
summarize_sims <- function(sims){
  sims %>%
    # Split the data into groups - one group per simulation for each scenario
    group_by(vacc_cov, vacc_eff, sim) %>%
    # collapse to one row
    summarize(
      final_size = max(exposed + infectious + recovered), # people never go back to susceptible; so max is always the value on last day - bascially cumulative sum
      peak_inf   = max(infectious), # largest number of infections on any single day
      peak_day   = day[which.max(infectious)], # day of peak infections
      end_day    = max(day[exposed + infectious > 0]), # end day of outbreak
      ongoing    = (exposed + infectious)[day == max(day)] > 0, # if outbreak is ongoing (TRUE/FALSE)
      .groups = "drop"
    )
}




