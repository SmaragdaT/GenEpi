#' Run Genetic Selection and Epidemic Simulations
#'
#' Simulates genetic selection for reduced susceptibility and
#' infectivity and summarises epidemic outcomes across generations.
#'
#' @param generations Number of generations
#' @param replicates Number of simulation replicates
#' @param selection_accuracy_susc Selection accuracy for susceptibility
#' @param selection_accuracy_inf Selection accuracy for infectivity
#' @param genetic_variance_susc Genetic variance in susceptibility
#' @param genetic_variance_inf Genetic variance in infectivity
#' @param transmission_rate Effective contact rate
#' @param recovery_rate Recovery rate
#' @param n_sires Number of sires
#' @param dams_per_sire Number of dams per sire
#' @param farm_size Number of animals per farm
#'
#' @return A list containing epidemic_severity and
#'   transmission_potential dataframes.
#' @export

run_selection_simulation <- function(
    generations, replicates,
    selection_accuracy_susc, selection_accuracy_inf,
    genetic_variance_susc, genetic_variance_inf,
    transmission_rate, recovery_rate,
    n_sires, dams_per_sire, farm_size) {
  
  # Temporary directory for simulation outputs
  old_wd <- getwd()
  sim_dir <- tempfile("simulation_")
  dir.create(sim_dir)
  
  on.exit({
    setwd(old_wd)
    unlink(sim_dir, recursive = TRUE)
  }, add = TRUE)
  
  setwd(sim_dir)
  
  # Reproducible simulation seeds
  set.seed(123)
  seeds <- sample.int(1000000, replicates)
  writeLines(as.character(seeds), "seed_data.txt")
  
  # Run simulation
  Sel_DataGen(
    nReps = replicates,
    nGens = generations,
    r.g = selection_accuracy_susc,
    r.f = selection_accuracy_inf,
    TRbeta = transmission_rate,
    RRgamma = recovery_rate,
    SigG.g = genetic_variance_susc,
    SigG.f = genetic_variance_inf,
    SigE.g = 2, SigE.f = 2,
    im.g = 0.798, xm.g = 0, ifem.g = 0, xfem.g = 0,
    im.f = 0.35, xm.f = -0.842, ifem.f = 0, xfem.f = 0,
    sires = n_sires,
    dpsire = dams_per_sire,
    gr.size = farm_size,
    freqDep = TRUE,
    reprnum = TRUE,
    save.pop = FALSE
  )
  
  # Read epidemic statistics
  phenotype <- read.table(
    "Inf_Stat_Susc_Inf_r07.txt",
    header = TRUE
  )
  
  # Epidemic severity
  epidemic_severity <- phenotype |>
    dplyr::group_by(gen) |>
    dplyr::summarise(
      mean_prop_inf = mean(Prop_inf),
      sd = sd(Prop_inf),
      .groups = "drop"
    )
  
  # Read SIR trajectories
  sir_data <- read.table(
    "SIRtime_Susc_Inf_r07.txt",
    header = TRUE
  )
  
  # Transmission potential
  transmission_potential <- sir_data |>
    dplyr::group_by(gen, repl, Group) |>
    dplyr::summarise(
      R = max(as.numeric(R) - 1),
      .groups = "drop"
    ) |>
    dplyr::group_by(gen, repl) |>
    dplyr::summarise(
      R0 = median(R),
      .groups = "drop"
    ) |>
    dplyr::group_by(gen) |>
    dplyr::summarise(
      R0 = mean(R0),
      sd = sd(R0),
      .groups = "drop"
    )
  
  # Return only the summaries
  list(
    epidemic_severity = epidemic_severity,
    transmission_potential = transmission_potential
  )
}