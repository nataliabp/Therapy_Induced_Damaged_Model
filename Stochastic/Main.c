

// One spatial dimension integrating through age structure

#include "Header.h"

int main(int argc, char **argv)
{
    // ================================================================
    // --- FILE POINTERS -------------------------------------
    // ================================================================
    FILE *INITIAL_POPULATION, *INITIAL_DAMAGED, *INITIAL_OXYGEN;
    FILE *SIM_DATA, *PARAMETERS, *PARAMETERS_DAMAGED;
    FILE *POPULATION, *OUTPUT_DATA, *MESSAGES;
    FILE *BIRTH_AGE, *DEATH_AGE, *AGE_DISTRIBUTION, *THERAPY_STATUS, *BIRTH_RATE, *THEORETICAL_FLUX;

    // ================================================================
    // --- VARIABLES & PARAMETERS -------------------------------------
    // ================================================================
    long i, x_slot, n_xslots = 0; // counters and tracers
    long n_files;
    double sampling_time_window = 0.0;
    long counter = 1;
    double t = 0.0, tau = 0.0, tstop = 0.0; // Internal units, Internal units, SI units

    struct age_structure **StochasticAges, **StochasticAgesDamaged;
    struct sim_parameters simulation;
    struct population_params pop1, pop2;

    double *oxygen_concentration, *oxygen_concentration_SI;
    long *ncells_per_slot, *ncells_damaged, *ncells_total;
    long total_number_of_cells; // overall number of cells in the system

    double Delta_x, Delta_t;
    double c_eq = 1.0;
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
    Read_params_population(&pop1, PARAMETERS);
    Read_params_population(&pop2, PARAMETERS_DAMAGED);
    Read_params_sim(&simulation, SIM_DATA, &tstop, &n_files, &Delta_x, &Delta_t);

    tstop = DAY_SEC * simulation.tStop;
    tstop = tstop / pop1.tau_p; 
    simulation.n_xslots = n_xslots;
    Delta_t = simulation.delta_t;
    Delta_x = simulation.delta_x;
    n_files = simulation.n_files;
   

    // ================================================================
    // --- OUTPUT PATHS & LABELS INITIALIZATION -----------------------
    // ================================================================
    char output_path1[200] = "OutputValuesPopulation";
    char output_path2[200] = "OutputValuesOxygen";
    char output_path_damaged[200] = "OutputValuesDamaged";
    char output_path_flux[200] = "TheoreticalFlux";
    char output_path_birthrate[200] = "ExactBirthRate";

    char usertag[100] = "";

    char label1[200] = "OutputValuesPopulation";
    char label2[200] = "OutputValuesOxygen";
    char label4[200] = "total_population_vs_time";
    char label_damaged[200] = "OutputValuesDamaged";
    char label_flux[200] = "TheoreticalFlux";
    char label_birthrate[200] = "ExactBirthRate";

    char create_folder[300] = "mkdir ";

    char output_path_ages[200] = "DividingCellsAges";
    char label_ages[200] = "DividingCellsAges.txt";
    char label_death_ages[200] = "DyingCellsAges.txt";
    char label_age_distribution[200] = "AgeDistribution";

    // ================================================================
    // --- USER TAG & MESSAGE FILE -----------------------------------
    // ================================================================
    strcpy(usertag, argv[7]);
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
        printf("Error: age at death file could not be opened \n");
        return (1);
    };

    if ((AGE_DISTRIBUTION = fopen(label_age_distribution, "w")) == NULL)
    {
        printf("Error: age at birth file could not be opened \n");
        return (1);
    };
    // Create "messages" file (with user tag)
    char label3[200] = "messages";
    strcat(label3, usertag);

    if ((MESSAGES = fopen(label3, "w")) == NULL)
    {
        printf("Error: output messages file could not be created \n");
        return (1);
    }

    Output_Setup(label1, usertag, label2, label_damaged, create_folder, label_flux, label_birthrate, output_path1, output_path2, output_path_damaged, output_path_birthrate, output_path_flux);

    // ================================================================
    // --- EQUILIBRIA COMPUTATION & DEBUG INFO ------------------------
    // ================================================================

    double ccr = (typical_oxy * severe_hypoxia) * (c_cr(simulation.p6_over_p3) / c_cr(1));

    Compute_equilibria(&simulation, &pop1, pop1_eq, c_eq);
    Compute_equilibria(&simulation, &pop2, pop2_eq, c_eq);

    fprintf(MESSAGES, "#population1 equilibria=%lf M X^-1\n", pop1.n_eq);
    fprintf(MESSAGES, "#population2 equilibria=%lf M X^-1\n", pop2.n_eq);
    fprintf(MESSAGES, "#oxygen equilibria=%lf M X^-1\n", simulation.c_eq);

    pop1_eq = 1.0;
    pop2_eq = 1.0;
    c_eq = 1.0;
    pop1.n_eq = pop1_eq;
    simulation.c_eq = c_eq;
    pop2.n_eq = pop2_eq;

    fprintf(MESSAGES, "We change the equilibria to adapt the code\n");
    fprintf(MESSAGES, "#population1 equilibria=%lf M X^-1\n", pop1.n_eq);
    fprintf(MESSAGES, "#population2 equilibria=%lf M X^-1\n", pop2.n_eq);
    fprintf(MESSAGES, "#oxygen equilibria=%lf M X^-1\n", simulation.c_eq);

    Write_Debug_Info(MESSAGES,
                     argv[0], argv[1], argv[2],
                     "pars_pop_1.ini", "pars_pop_2.ini",
                     "pars_sim.ini",
                     &simulation, &pop1, &pop2);

    fprintf(MESSAGES, "#Total time in seconds=%lf \n", tstop);
    // fclose(MESSAGES);

    // ================================================================
    // --- ADIMENSIONALIZATION ----------------------------------------
    // ================================================================
    Rescale_parameters(&simulation, &pop1, ccr);
    Rescale_parameters(&simulation, &pop2, ccr);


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
                                         &pop1, &simulation,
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
                                     &pop2, &simulation,
                                     oxygen_concentration))
{
    fprintf(stderr, "Error: Mismatched n_xslots in damaged population\n");
    exit(1);
}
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
    // --- INITIALIZATION OF PROPENSITIES -----------------------------
    // ================================================================
    Initialize_propensities(&simulation, &pop1, &pop2,
                            StochasticAges, StochasticAgesDamaged,
                            oxygen_concentration);

    hour = time(NULL);
    srand48(hour);
    long counter_tau = 0;

    // ================================================================
    // --- AGE DISTRIBUTION OUTPUT (INITIAL) --------------------------
    // ================================================================
    for (int j = 0; j < (ncells_per_slot)[1]; j++)
        fprintf(AGE_DISTRIBUTION, "%lf ", ((StochasticAges)[1]->age_distribution)[j]);
    fprintf(AGE_DISTRIBUTION, "\n\n");

    for (int j = 0; j < (ncells_per_slot)[0]; j++)
        fprintf(AGE_DISTRIBUTION, "%lf ", ((StochasticAges)[0]->age_distribution)[j]);
    fprintf(AGE_DISTRIBUTION, "\n\n");

    // ================================================================
    // --- THERAPY SETUP ---------------------------------------------
    // ================================================================
    double therapy_interval = simulation.therapy_interval * DAY_SEC/pop1.tau_p;
    double therapy_duration = simulation.therapy_duration * HOUR_SEC/pop1.tau_p;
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

    // ================================================================
    // --- ALLOCATE ARRAYS FOR FLUX & BIRTH RATE ----------------------
    // ================================================================
    double *exact_birth_rate = malloc(n_xslots * sizeof(double));
    double *lambda = malloc(n_xslots * sizeof(double));
    double *division_threshold = malloc(n_xslots * sizeof(double));
    double *flux = malloc(n_xslots * sizeof(double));

    if (!exact_birth_rate || !lambda || !division_threshold || !flux)
    {
        fprintf(stderr, "Error: memory allocation failed for analysis arrays\n");
        exit(1);
    }

    for (int i = 0; i < n_xslots; i++)
        ncells_total[i] = ncells_damaged[i] + ncells_per_slot[i];

    clock_t start_time, end_time;
    double total_time;
    start_time = clock(); // Start the clock
    printf("DELTA T is %lf\n", simulation.delta_t); 
    int h = 0; 
   
    printf("tstop %lf", tstop); 
    sampling_time_window = tstop / n_files;
    printf("death rate hat of pop 2 is %.15lf \n", pop2.death_rate_hat); 
    printf("death rate of pop 2 is %lf \n", pop2.death_rate);    
     printf("death rate hat of pop 1 is %lf \n", pop1.death_rate_hat); 
    printf("death rate of pop 1 is %.15lf \n", pop1.death_rate); 
    while (t < tstop)
    {
        h ++; 
        // printf("h is %d\n", h); 
        int therapy = Is_in_therapy(t, therapy_calendar);
        if (therapy == 1)
        {
            simulation.survival_rate = therapy_dose;
        }
        else
        {
            simulation.survival_rate = 1.0;
        }
        
        Check_for_extra_memory(StochasticAges, n_xslots);
        Check_for_extra_memory(StochasticAgesDamaged, n_xslots);
        // printf(" c infinite is %lf \n ", c_eq); 
        r1 = drand48();
        r2 = drand48();
        total_propensity = Compute_total_propensity(StochasticAges, StochasticAgesDamaged, n_xslots);
        tau = log(1 / r1) / total_propensity;
        // printf("tau is %lf \n", tau); 
    
        if (t + tau >= counter * sampling_time_window)
        {
            printf("tau is %lf \n", tau); 
            Compute_division_threshold(&simulation, &pop1, division_threshold, oxygen_concentration, n_xslots - 1);
            // CHECK BIRTH RATE WITH THEORETICAL FLUX OF DAMAGED CELLS
            for (i = 0; i < n_xslots; i++)
            {
                if (StochasticAges[i]->ncells > 0)
                {
                    exact_birth_rate[i] = (StochasticAges[i]->propensity_vector[BIRTH]) / (StochasticAges[i]->ncells);
                }
                else
                {
                    exact_birth_rate[i] = 0.0;
                }
                lambda[i] = Get_Eigenvalue(division_threshold[i], pop1.death_rate_hat, simulation.survival_rate);
                // printf("division threhsold is %lf \n", division_threshold[i]);
                
                // printf("lambda %lf \n", lambda[i]); 
                // printf("pop1 death rate %lf \n", pop1.death_rate_hat);
                // printf("survival rate %lf \n", simulation.survival_rate);


                flux[i] = (lambda[i] + pop1.death_rate_hat) / (2 * simulation.survival_rate - 1);
            }

            strcpy(output_path1, label1);
            Print_Vector_Long(OUTPUT_DATA, output_path1, counter, n_xslots, ncells_per_slot);
            strcpy(output_path2, label2);
            for (size_t i = 0; i < n_xslots; i++)
            {
                oxygen_concentration_SI[i] = oxygen_concentration[i] * c_eq;
            }
            Print_Vector_Double(OUTPUT_DATA, output_path2, counter, n_xslots, oxygen_concentration_SI);
            strcpy(output_path_flux, label_flux);
            Print_Vector_Double(OUTPUT_DATA, output_path_flux, counter, n_xslots, flux);
            strcpy(output_path_birthrate, label_birthrate);
            Print_Vector_Double(OUTPUT_DATA, output_path_birthrate, counter, n_xslots, exact_birth_rate);
            total_number_of_cells = 0.0;
            for (x_slot = 0; x_slot < n_xslots; x_slot++)
            {
                total_number_of_cells = total_number_of_cells + ncells_per_slot[x_slot];
            };
            fprintf(POPULATION, "%lf %ld\n", t + tau, total_number_of_cells);
            strcpy(output_path_damaged, label_damaged);
            Print_Vector_Long(OUTPUT_DATA, output_path_damaged, counter, n_xslots, ncells_damaged);
            fprintf(stdout, "Time mark t=%lf\n", counter * sampling_time_window);
            counter++;
        };

        GlobalPDE_Handler_Implicit(&simulation, &pop1, &pop2,
                                   tau,
                                   oxygen_concentration,
                                   ncells_total, counter_tau);

        Determine_event(&simulation, &pop1, &pop2,
                        &firing_slot,
                        &firing_reaction, // 0 = BIRTH, ..., 3 = RDIFF
                        &firing_cell,
                        &firing_population, // 1 o 2
                        StochasticAges,
                        StochasticAgesDamaged,
                        total_propensity * r2);
        Advance_ages(StochasticAges,
                     n_xslots,
                     tau);
        Advance_ages(StochasticAgesDamaged,
                     n_xslots,
                     tau);
        //////////////////////////////
        r3 = drand48();
        // printf("r3 %lf\n", r3);
        r4 = drand48();

        // NABP: computing dividing cells age
        //  Assuming these are declared at a global scope or passed around where needed

        dividingCellAge = -1;
        dyingCellAge = -1;

        Handle_event(&simulation, &pop1, &pop2,
                     StochasticAges, StochasticAgesDamaged,
                     firing_slot,
                     firing_reaction,
                     firing_cell,
                     firing_population,
                     ncells_per_slot, ncells_damaged,
                     r3, r4, &dividingCellAge, &dyingCellAge);

        if (dividingCellAge != -1)
        {
            fprintf(BIRTH_AGE, "%lf %lf \n", t, dividingCellAge * pop1.tau_p);
        };

        if (dyingCellAge != -1)
        {
            fprintf(DEATH_AGE, "%lf %lf \n", t, dyingCellAge * pop1.tau_p);
        };
        // Birth propensities are not updated here
        // printf("before update birth issues \n");

        Update_birth_issues(&simulation, &pop1,
                            StochasticAges,
                            oxygen_concentration);
        // Update_birth_issues(&simulation, &pop2,
        //                     StochasticAgesDamaged,
        //                     oxygen_concentration);

        for (int i = 0; i < n_xslots; i++)
        {
            ncells_total[i] = ncells_damaged[i] + ncells_per_slot[i]; // for oxygen consumption
        }
        t = t + tau;

    }; // end main while

    end_time = clock();                                                     // Stop the clock
    total_time = ((double)(end_time - start_time)) / CLOCKS_PER_SEC;        // Convert to seconds
    fprintf(MESSAGES, "Total simulation time: %lf seconds \n", total_time); // Print the result
    fprintf(MESSAGES, "Tiempo final=%lf \n", t);

    /***************************************/
    FILE *SIMULATION_TIME = fopen("Simulation_time.txt", "w"); // Open file for writing
    if (SIMULATION_TIME == NULL)
    {
        printf("Error: TIME SIMULATION file could not be opened \n");
        return (1);
    };

    fprintf(SIMULATION_TIME, "%f\n", total_time); // Write the number to the file
    fprintf(MESSAGES, "%f\n", total_time);        // Write the number to the file
    fclose(SIMULATION_TIME);
    /***************************************/
    for (int j = 0; j < (ncells_per_slot)[1]; j++)
    {
        fprintf(AGE_DISTRIBUTION, "%lf ",
                ((StochasticAges)[1]->age_distribution)[j]);
    }
    printf("num iterations %d", h); 
    // CLOSING FILES AND RETRIEVING MEMORY
    fclose(MESSAGES);
    fclose(POPULATION);
    fclose(BIRTH_AGE);
    fclose(DEATH_AGE);
    fclose(INITIAL_POPULATION);
    fclose(INITIAL_DAMAGED);
    fclose(AGE_DISTRIBUTION);
    printf("t final %lf", t); 
    printf("tstop %lf", tstop); 
    for (i = 0; i < n_xslots; i++)
    {
        free(StochasticAges[i]->age_distribution);
        free(StochasticAges[i]);
    };
    for (i = 0; i < n_xslots; i++)
    {
        free(StochasticAgesDamaged[i]->age_distribution);
        free(StochasticAgesDamaged[i]);
    };
    // free(StochasticAges);
    // free(StochasticAgesDamaged);
    free(ncells_per_slot);
    free(oxygen_concentration);
    free(ncells_damaged);
    free(exact_birth_rate);
    free(division_threshold);
    free(lambda);
    free(flux);
    fclose(THERAPY_STATUS);
    return (0);

} // end main
