

// One spatial dimension integrating through age structure

#include "Header.h"

int main(int argc, char **argv)
{

  FILE *INITIAL_POPULATION, *INITIAL_DAMAGED, *INITIAL_OXYGEN;
  FILE *POPULATION, *OUTPUT_DATA, *MESSAGES;
  FILE *PARAMETERS, *PARAMETERS_DAMAGED, *SIM_DATA;
  FILE *BIRTH_AGE, *DEATH_AGE, *AGE_DISTRIBUTION, *AGE_DISTRIBUTION_B;
  FILE *SIMULATION_TIME, *THERAPY_STATUS;

  long i, x_slot, n_xslots = 0; // counters and tracers
  long n_files;
  double sampling_time_window = 0.0;
  long counter = 1;

  double t = 0.0, tau = 0.0, tstop = 0.0; // Internal units, Internal units, SI units

  struct age_structure **StochasticAges, **StochasticAgesDamaged; // SI units at input, then converted to internal units
  struct sim_parameters simulation;
  struct population_params pop, popDam;

  double *oxygen_concentration, *oxygen_concentration_SI;
  double *ncells_per_slot, *ncells_damaged, *ncells_total; // number of cells at each spatial slot, regardless of their age
  long total_number_of_cells;                              // overall number of cells in the system

  double Delta_x, Delta_t; // grid size (SI units)

  double c_eq = -1.0;
  double pop_eq, popDam_eq;

  int output_iter = 0;
  int hour;              // to seed the random number generator
  double r1, r2, r3, r4; // random numbers
  double total_propensity;
  double pop1_eq, pop2_eq;

  long firing_slot = -1, firing_cell = -1;
  int firing_population = -1, firing_reaction = 0;
  double dividingCellAge = -1, dyingCellAge = -1;

  // ================================================================
  // --- ARGUMENT CHECK ---------------------------------------------
  // ================================================================
  if (argc != 8)
  {
    printf("Error, incorrect argument number\n");
    printf("Use as: \n exec_name  \n initial_population_file \n initial_oxygen_file \n initial_damaged_file \n population_parameters_file \n simulation_parameters_file \n output_files_tag \n");
    return (1);
  };

  // ================================================================
  // --- OPEN INPUT FILES -------------------------------------------
  // ================================================================
  if ((INITIAL_POPULATION = fopen(argv[1], "rt")) == NULL)
  {
    fprintf(stderr, "Error opening %s\n", argv[1]);
    return 1;
  }
  if ((INITIAL_OXYGEN = fopen(argv[2], "rt")) == NULL)
  {
    fprintf(stderr, "Error opening %s\n", argv[2]);
    return 1;
  }
  if ((INITIAL_DAMAGED = fopen(argv[6], "rt")) == NULL)
  {
    fprintf(stderr, "Error opening %s\n", argv[6]);
    return 1;
  }
  if ((PARAMETERS = fopen(argv[3], "rt")) == NULL)
  {
    fprintf(stderr, "Error opening %s\n", argv[3]);
    return 1;
  }
  if ((PARAMETERS_DAMAGED = fopen(argv[4], "rt")) == NULL)
  {
    fprintf(stderr, "Error opening %s\n", argv[4]);
    return 1;
  }
  if ((SIM_DATA = fopen(argv[5], "rt")) == NULL)
  {
    fprintf(stderr, "Error opening %s\n", argv[5]);
    return 1;
  }
  if ((THERAPY_STATUS = fopen("therapy_status.txt", "w")) == NULL)
  {
    printf("Error: therapy status file could not be opened \n");
    return (1);
  };
  fprintf(THERAPY_STATUS, "#Time(s)\tTherapyStatus(0=No,1=Yes)\n");

  // ================================================================
  // --- READ DATA -------------------------------------------
  // ================================================================
  Read_params_population(&pop, PARAMETERS);
  Read_params_population(&popDam, PARAMETERS_DAMAGED);
  Read_params_sim(&simulation, SIM_DATA, &tstop, &n_files, &Delta_x, &Delta_t);

  tstop = DAY_SEC * simulation.tStop;
  simulation.n_xslots = n_xslots;
  Delta_t = simulation.delta_t;
  Delta_x = simulation.delta_x;
  n_files = simulation.n_files;
  sampling_time_window = tstop / n_files;

  // ================================================================
  // --- OUTPUT PATHS & LABELS INITIALIZATION -----------------------
  // ================================================================
  char output_path1[200] = "OutputValuesPopulation";
  char output_path2[200] = "OutputValuesOxygen";
  char output_path_damaged[200] = "OutputValuesDamaged";
  char usertag[100] = "";
  char label1[200] = "OutputValuesPopulation";
  char label2[200] = "OutputValuesOxygen";
  char label3[200] = "messages";
  char label4[200] = "total_population_vs_time";
  char label_damaged[200] = "OutputVauesDamaged";
  char create_folder[300] = "mkdir ";
  char output_path_ages[200] = "DividingCellsAges";
  char label_ages[200] = "DividingCellsAges.txt";
  char label_death_ages[200] = "DyingCellsAges";
  char label_age_distribution[200] = "AgeDistribution";
  char label_simulation_time[200] = "SimulationTime";
  char label_age_distribution_b[200] = "AgeDistribution_B";

  // ================================================================
  // --- USER TAG & MESSAGE FILE -----------------------------------
  // ================================================================
  strcpy(usertag, argv[7]);
  strcat(label4, usertag);
  if ((INITIAL_POPULATION = fopen(argv[1], "rt")) == NULL)
  {
    printf("Error: initial_population_file could not be opened \n");
    return (1);
  };

  if ((INITIAL_OXYGEN = fopen(argv[2], "rt")) == NULL)
  {
    printf("Error: initial_oxygen_file could not be opened \n");
    return (1);
  };

  if ((PARAMETERS = fopen(argv[3], "rt")) == NULL)
  {
    printf("Error: population_parameters_file could not be opened \n");
    return (1);
  };

  if ((SIM_DATA = fopen(argv[4], "rt")) == NULL)
  {
    printf("Error: simulation_parameters_file could not be opened \n");
    return (1);
  };

  strcpy(usertag, argv[5]);
  strcat(label4, usertag);

  if ((POPULATION = fopen(label4, "w")) == NULL)
  {
    printf("Error: output_population_file could not be opened \n");
    return (1);
  };

  if ((BIRTH_AGE = fopen(label_ages, "w")) == NULL)
  {
    printf("Error: age at birth file could not be opened \n");
    return (1);
  };

  if ((DEATH_AGE = fopen(label_death_ages, "w")) == NULL)
  {
    printf("Error: age at birth file could not be opened \n");
    return (1);
  };

  if ((AGE_DISTRIBUTION = fopen(label_age_distribution, "w")) == NULL)
  {
    printf("Error: age distribution file could not be opened \n");
    return (1);
  };

  if ((AGE_DISTRIBUTION_B = fopen(label_age_distribution_b, "w")) == NULL)
  {
    printf("Error: age distribution b file could not be opened \n");
    return (1);
  };
  if ((SIMULATION_TIME = fopen(label_simulation_time, "w")) == NULL)
  {
    printf("Error: simulation time file could not be opened \n");
    return (1);
  };

  strcat(label3, usertag);
  if ((MESSAGES = fopen(label3, "w")) == NULL)
  { // Master output file
    printf("Error: output messages file could not be created \n");
    return (1);
  };

  Output_Setup(label1, usertag, label2, label_damaged, create_folder, output_path1, output_path2, output_path_damaged);

  // ================================================================
  // --- EQUILIBRIA COMPUTATION & DEBUG INFO ------------------------
  // ================================================================

  double ccr = (typical_oxy * severe_hypoxia) * (c_cr(simulation.p6_over_p3) / c_cr(1));

  Compute_equilibria(&simulation, &pop, pop_eq, c_eq);
  Compute_equilibria(&simulation, &popDam, popDam_eq, c_eq);

  fprintf(MESSAGES, "#population1 equilibria=%lf M X^-1\n", pop.n_eq);
  fprintf(MESSAGES, "#population2 equilibria=%lf M X^-1\n", popDam.n_eq);
  fprintf(MESSAGES, "#oxygen equilibria=%lf M X^-1\n", simulation.c_eq);

  pop_eq = 1.0;
  popDam_eq = 1.0;
  c_eq = 1.0;
  pop.n_eq = pop_eq;
  simulation.c_eq = c_eq;
  popDam.n_eq = popDam_eq;

  fprintf(MESSAGES, "We change the equilibria to adapt the code\n");
  fprintf(MESSAGES, "#population1 equilibria=%lf M X^-1\n", pop.n_eq);
  fprintf(MESSAGES, "#population2 equilibria=%lf M X^-1\n", popDam.n_eq);
  fprintf(MESSAGES, "#oxygen equilibria=%lf M X^-1\n", simulation.c_eq);

  Write_Debug_Info(MESSAGES,
                   argv[0], argv[1], argv[2],
                   "pars_pop_1.ini", "pars_pop_2.ini",
                   "pars_sim.ini",
                   &simulation, &pop, &popDam);

  fprintf(MESSAGES, "#Total time in seconds=%lf \n", tstop);
  fclose(MESSAGES);

  // ================================================================
  // --- ADIMENSIONALIZATION ----------------------------------------
  // ================================================================
  Rescale_parameters(&simulation, &pop, ccr);
  Rescale_parameters(&simulation, &popDam, ccr);

  // ================================================================
  // --- Initial Data  ----------------------------------------
  // ================================================================
  n_xslots = Read_Init_Space_Oxygen(INITIAL_OXYGEN, &oxygen_concentration);
  Print_Vector_Double(OUTPUT_DATA, output_path2, output_iter, n_xslots, oxygen_concentration);

  for (i = 0; i < n_xslots; i++)
    oxygen_concentration[i] /= c_eq;

  if (n_xslots != Read_Init_Population(INITIAL_POPULATION,
                                       &StochasticAges,
                                       &ncells_per_slot,
                                       &pop, &simulation,
                                       oxygen_concentration))
  {
    fprintf(stderr, "Mismatched number of spatial cells, aborting execution\n");
    exit(1);
  }

  if ((oxygen_concentration_SI = (double *)malloc(n_xslots * sizeof(double))) == NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  }

  if ((ncells_total = (long *)malloc(n_xslots * sizeof(long))) == NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  }

  if (n_xslots != Read_Init_Population(INITIAL_DAMAGED,
                                       &StochasticAgesDamaged,
                                       &ncells_damaged,
                                       &popDam, &simulation,
                                       oxygen_concentration))
    ;

  Print_Vector_Long(OUTPUT_DATA, output_path_damaged, output_iter, n_xslots, ncells_damaged);

  simulation.n_xslots = n_xslots;
  Print_Vector_Long(OUTPUT_DATA, output_path1, output_iter, n_xslots, ncells_per_slot);

  // ================================================================
  // --- SORT INITIAL AGE DISTRIBUTIONS -----------------------------
  // ================================================================
  for (i = 0; i < n_xslots; i++)
    qsort((StochasticAges[i]->age_distribution), ncells_per_slot[i], sizeof(double), cmpfunc);

  total_number_of_cells = 0.0;
  for (x_slot = 0; x_slot < n_xslots; x_slot++)
    total_number_of_cells += ncells_per_slot[x_slot];

  fprintf(POPULATION, "%lf %ld \n", t, total_number_of_cells);

  // ================================================================
  // --- THERAPY SETUP ---------------------------------------------
  // ================================================================
  double therapy_interval = simulation.therapy_interval * DAY_SEC;
  double therapy_duration = simulation.therapy_duration * HOUR_SEC;
  double therapy_dose = simulation.therapy_dose;

  gsl_matrix *therapy_calendar = Therapy_Intervals(tstop, therapy_duration, therapy_interval);
  size_t n_intervals = therapy_calendar->size1;

  FILE *THERAPY_INFO = fopen("Therapy_info.txt", "w");
  if (THERAPY_INFO == NULL)
  {
    fprintf(stderr, "Error: could not open Therapy_info.txt for writing\n");
    exit(1);
  }

  fprintf(THERAPY_INFO, "# Total time in days %f \n", simulation.tStop);
  fprintf(THERAPY_INFO, "# Total time in seconds %f \n", tstop);
  fprintf(THERAPY_INFO, "# Therapy interval in days %f \n", simulation.therapy_interval);
  fprintf(THERAPY_INFO, "# Therapy duration in hours %f \n", simulation.therapy_duration);
  fprintf(THERAPY_INFO, "# Therapy interval in seconds %f \n", therapy_interval);
  fprintf(THERAPY_INFO, "# Therapy duration in seconds %f \n", therapy_duration);
  fprintf(THERAPY_INFO, "# Therapy dose (survival fraction) %lf \n", therapy_dose);
  fprintf(THERAPY_INFO, "# Intervalo de terapia (inicio - fin) y duración:\n");
  fprintf(THERAPY_INFO, "# Total de dosis: %ld\n", n_intervals);

  for (size_t i = 0; i < n_intervals; i++)
  {
    double start = gsl_matrix_get(therapy_calendar, i, 0);
    double end = gsl_matrix_get(therapy_calendar, i, 1);
    double duration = end - start;
    fprintf(THERAPY_INFO, "Dosis %zu: inicio = %.2f, fin = %.2f, duración = %.2f\n",
            i + 1, start, end, duration);
  }
  fclose(THERAPY_INFO);

  // computing and printing total number of cells
  total_number_of_cells = 0.0;
  for (x_slot = 0; x_slot < n_xslots; x_slot++)
  {
    total_number_of_cells = total_number_of_cells + ncells_per_slot[x_slot];
  };
  fprintf(POPULATION, "%lf %ld \n", t, total_number_of_cells);

  // Threshold for the HYBRID MODEL
  double beta = 0.2; // To control the threshold
  double threshold;
  int *deterministic_slots = NULL;
  int *stochastic_slots = NULL;
  int n_detSlots, n_stochSlots, interfaceIndex;
  double **determinist_population, **stochastic_population;

  // Divide the domain into the deterministic domain, the stochastic domain and
  // select the interface

  // master handler

  // seeding the random number generator
  hour = time(NULL);
  srand48(hour);

  /*****************/

  /******************************/

  long counter_tau = 0; // counter to see how many iterations are done inside to
                        // reach tau internally
  double *division_threshold;
  double *lambda;

  if ((division_threshold = (double *)malloc(sizeof(double) * n_xslots)) ==
      NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  };

  if ((lambda = (double *)malloc(sizeof(double) * n_xslots)) == NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  };

  clock_t start_time, end_time;
  double total_time;
  start_time = clock(); // Start the clock

  gsl_rng *rng = gsl_rng_alloc(gsl_rng_mt19937); // Mersenne Twister RNG
  gsl_rng_set(rng, time(NULL));                  // Seed with current time

  int first_stoch_slot = 1;
  int another_slot = 4;
  for (int j = 0; j < (ncells_per_slot)[1]; j++)
  {

    fprintf(AGE_DISTRIBUTION, "%lf ",
            ((StochasticAges)[1]->age_distribution)[j]);
  }
  fprintf(AGE_DISTRIBUTION, "\n\n"); // Separate slots for readability

  for (int j = 0; j < (ncells_per_slot)[another_slot]; j++)
  {

    fprintf(AGE_DISTRIBUTION_B, "%lf ",
            ((StochasticAges)[another_slot]->age_distribution)[j]);
  }
  fprintf(AGE_DISTRIBUTION_B, "\n\n"); // Separate slots for readability

  // MAIN LOOP BEGINS
  while (t < tstop)
  {

    threshold = beta * GetMax(ncells_per_slot, n_xslots);
    Compute_subdomains(ncells_per_slot, n_xslots, threshold,
                       &deterministic_slots, &stochastic_slots, &n_detSlots,
                       &n_stochSlots, &interfaceIndex);

    double s = fmod(ncells_per_slot[interfaceIndex], 1.0); // fractional part

    // Generate a random number in [0,1)
    double r = gsl_rng_uniform(rng);

    if (r < s)
    {
      ncells_per_slot[interfaceIndex] += 1 - s;
    }
    else
    {
      ncells_per_slot[interfaceIndex] -= s;
      // ncells_per_slot[interfaceIndex-1] += 1;
      double fraction_per_det_slot = s / (n_detSlots - 1);
      ncells_per_slot[interfaceIndex - 1] += s;
      for (int i = 0; i < n_detSlots - 1; i++)
      {
        int idx = deterministic_slots[i];
        ncells_per_slot[idx] += fraction_per_det_slot;
      }
    }

    Compute_division_threshold(&simulation, &pop, division_threshold,
                               oxygen_concentration, n_xslots - 1);

    Initialize_propensities_hybrid(&simulation, &pop, &popDam, StochasticAges, StochasticAgesDamaged,
                                   oxygen_concentration, &n_stochSlots,
                                   &stochastic_slots, division_threshold);
    // Check memory (if needed)
    Check_for_extra_memory(StochasticAges, n_xslots);

    r1 = drand48();
    r2 = drand48();

    /*
    Only for the stochastic slots or not???? Can be 0 sometimes (at least the
    1st one)

    if first iteration:
        use propensity of all slots
    else:
        use propensity only of stochastic slots
    */
    total_propensity = Compute_total_propensity(StochasticAges, &n_stochSlots,
                                                &stochastic_slots);

    if (total_propensity == 0)
    {
      tau = simulation.Delta_t_hat;
    }
    else
    {
      // In the hybrid algorithm, tau is generated from the total stochastic
      // propensity.
      tau = log(1 / r1) / total_propensity;
    }
    printf("tau is %lf \n", tau);
    // Printing outputs at prescribed times
    if (t + tau >= counter * sampling_time_window)
    {
      strcpy(output_path1, label1);
      Print_Vector_Double(OUTPUT_DATA, output_path1, counter, n_xslots,
                          ncells_per_slot);

      // Convert oxygen concentrations back to SI for output
      for (size_t i = 0; i < n_xslots; i++)
      {
        oxygen_concentration_SI[i] = oxygen_concentration[i] * c_eq;
      }
      strcpy(output_path2, label2);
      Print_Vector_Double(OUTPUT_DATA, output_path2, counter, n_xslots,
                          oxygen_concentration_SI);

      total_number_of_cells = 0;
      for (x_slot = 0; x_slot < n_xslots; x_slot++)
      {
        total_number_of_cells += ncells_per_slot[x_slot];
      }
      fprintf(POPULATION, "%lf %ld\n", t + tau, total_number_of_cells);
      fprintf(stdout, "Time mark t = %lf\n", counter * sampling_time_window);
      counter++;
    } // end if printing outputs

    // Update oxygen using your implicit PDE handler
    Oxygen_PDE_Handler_Implicit(&simulation, tau, oxygen_concentration,
                                ncells_per_slot, counter_tau);

    if (total_propensity != 0)
    {
      Determine_event(&simulation, &pop, &popDam, &firing_slot, &firing_reaction, &firing_cell,
                      StochasticAges, StochasticAgesDamaged, total_propensity * r2, &n_stochSlots,
                      &stochastic_slots);
    }

    // We advance all slots. No matter which one is stochastic or deterministic
    // so next iteration we have all slots updated in case the interface changes
    Advance_ages(StochasticAges, n_xslots, tau);
    r3 = drand48();
    dividingCellAge = -1;
    dyingCellAge = -1;

    if (total_propensity != 0)
    {
      Handle_event(&simulation, pop1, pop2, StochasticAges, firing_slot, firing_reaction,
                   firing_cell, ncells_per_slot, r3, &dividingCellAge,
                   &dyingCellAge, &n_stochSlots, &stochastic_slots);

      // (4) Update birth issues and any other reactions if necessary.
    }

    Population_PDE_Handler_Implicit(&parameters, tau, ncells_per_slot,
                                    division_threshold, oxygen_concentration,
                                    lambda, &n_detSlots, &deterministic_slots);
    Update_birth_issues(&parameters, StochasticAges, oxygen_concentration);

    // Store age distribution

    // Finally, advance time by tau.
    t = t + tau;
  } // end while(t<tstop)

  end_time = clock(); // Stop the clock
  total_time =
      ((double)(end_time - start_time)) / CLOCKS_PER_SEC; // Convert to seconds
  fprintf(MESSAGES, "\n Hybrid Total simulation time: %lf seconds \n",
          total_time); // Print the result

  fprintf(MESSAGES, "Tiempo final=%lf \n", t);

  fprintf(SIMULATION_TIME, "%f\n", total_time); // Write the number to the file

  for (int j = 0; j < (ncells_per_slot)[first_stoch_slot]; j++)
  {

    fprintf(AGE_DISTRIBUTION, "%lf ",
            ((StochasticAges)[first_stoch_slot]->age_distribution)[j]);
  }

  for (int j = 0; j < (ncells_per_slot)[another_slot]; j++)
  {

    fprintf(AGE_DISTRIBUTION_B, "%lf ",
            ((StochasticAges)[another_slot]->age_distribution)[j]);
  }

  /***************************************/

  /***************************************/

  // CLOSING FILES AND RETRIEVING MEMORY
  fclose(MESSAGES);
  fclose(POPULATION);
  fclose(BIRTH_AGE);
  fclose(DEATH_AGE);
  fclose(AGE_DISTRIBUTION);
  fclose(AGE_DISTRIBUTION_B);
  fclose(SIMULATION_TIME);

  for (i = 0; i < n_xslots; i++)
  {
    free(StochasticAges[i]->age_distribution);
    free(StochasticAges[i]);
  };
  free(StochasticAges);
  free(ncells_per_slot);
  free(oxygen_concentration);
  free(division_threshold);
  free(stochastic_slots);
  free(deterministic_slots);
  free(lambda);
  gsl_rng_free(rng);

  return (0);

} // end main
