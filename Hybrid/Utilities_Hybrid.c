

#include "Header.h"

// SUBROUTINES

// Reverses a string
// This is an example in Kernigan-Ritchie's book
void reverse(char s[]) {

  int c, i, j;

  for (i = 0, j = strlen(s) - 1; i < j; i++, j--) {
    c = s[i];
    s[i] = s[j];
    s[j] = c;
  };
}; // end reverse

// Converts an integer n into a string of characters s
// This is an example in Kernigan-Ritchie's book
void itoa(int n, char s[]) {

  int i, sign;

  if ((sign = n) < 0) {
    n = -n;
  };
  i = 0;

  do {
    s[i++] = n % 10 + '0';
  } while ((n /= 10) > 0);

  if (sign < 0) {
    s[i++] = '-';
  };
  s[i] = '\0';
  reverse(s);

}; // end itoa

// Data output handling
void Print_Vector(FILE *OUTPUT_DATA, // where to print the stuff
                  char *output_path, // where is that file located
                  int iteration,     // current iteration of the method
                  long vector_size, double *vector) {

  char extension[5] = ".txt";
  char tag[7] = "";
  long slot;

  itoa(iteration, tag);
  strcat(output_path, tag);
  strcat(output_path, extension);

  if ((OUTPUT_DATA = fopen(output_path, "w")) == NULL) {
    fprintf(stderr, "Error: output file could not be opened\n");
    exit(1);
  };
  // print the stuff:
  for (slot = 0; slot < vector_size - 1; slot++) {
    fprintf(OUTPUT_DATA, "%.10lf\n", vector[slot]);
  };
  fprintf(OUTPUT_DATA, "%.10lf", vector[slot]);

  // close the file
  fclose(OUTPUT_DATA);

}; // end Print_Vector

// Same as before but oncluding abcissae
void Print_VectorLocation(FILE *OUTPUT_DATA, // where to print the stuff
                          char *output_path, // where is that file located
                          char iteration,    // current iteration of the method
                          long vector_size, double *vector) {

  char extension[5] = ".txt";
  char tag[7] = "";
  long slot;

  itoa(iteration, tag);
  strcat(output_path, tag);
  strcat(output_path, extension);

  if ((OUTPUT_DATA = fopen(output_path, "w")) == NULL) {
    fprintf(stderr, "Error: output file could not be opened\n");
    exit(1);
  };
  // print the stuff:
  for (slot = 0; slot < vector_size; slot++) {
    fprintf(OUTPUT_DATA, "%ld %lf\n", slot, vector[slot]);
  };
  // close the file
  fclose(OUTPUT_DATA);

}; // end Print_VectorLocation

// Computing the coarse-grained proliferation rate lambda
// Including a survival rate (see eq. 48 de la Cruez et al 2016)
// We removed tau_p since we perform with adimensional units (see implementation
// notes)

// Specific routine to get the highest value in a given array
// Useful for those cases in which we do not loop through age structure
double GetMax(double *number_of_cells, long n_xslot) {

  double temp_store = 0;
  long x_slot;

  for (x_slot = 0; x_slot < n_xslot; x_slot++) {
    if (number_of_cells[x_slot] > temp_store) {
      temp_store = number_of_cells[x_slot];
    };
  };

  return (temp_store);

}; // end GetMax

// Specific routine to get the highest value in a given array
// Useful for those cases in which we do not loop through age structure
double GetMax_long(long *number_of_cells, long n_xslot) {

  double temp_store = 0;
  long x_slot;

  for (x_slot = 0; x_slot < n_xslot; x_slot++) {
    if (number_of_cells[x_slot] > temp_store) {
      temp_store = number_of_cells[x_slot];
    };
  };

  return (temp_store);

}; // end GetMax

// Stuff to compute division thresholds depending on the spatial location
void Compute_division_threshold(
  struct sim_parameters *sim, 
    struct population_params *pop,
    double *division_threshold, // array encoding that info vs spatial location
    double *oxygen_concentration, // current oxygen concentration vs space
    long right_boundary // rightmost slot entering the computation (aka nslots
                        // here)
) {

  long x_slot;

  double p6_over_p3;
  double c_crit;
  double aminus_hat;

  p6_over_p3 = (sim->p6_over_p3);
  c_crit = (sim->critical_oxy_hat);
  aminus_hat = (pop->a_minus_hat);

  if (p6_over_p3 > r_cr) {
    for (x_slot = 0; x_slot <= right_boundary; x_slot++) {
      // division_threshold[x_slot]=aplus*exp(-oxygen_concentration[x_slot]/cecero)/Delta_t;
      fprintf(stderr, "Vuelva usted manana\n");
    };
  } else {

    for (x_slot = 0; x_slot <= right_boundary; x_slot++) {
      if (oxygen_concentration[x_slot] <= c_crit) {
        division_threshold[x_slot] = INFINITE_TIME;
      } else {

        // division_threshold[x_slot] =
        // aminus_hat*(pow(1+exp(7.5*(oxygen_concentration[x_slot]-c_crit)),
        // -1));
        division_threshold[x_slot] =
            aminus_hat *
            pow(oxygen_concentration[x_slot] / c_crit - 1, -beta_oxy);
      };
    };
  };

}; // end Compute_division_threshold

// NOTES: 1) as it stands, cells do not freeze when they enter quiescence
// PERO ESTO YA ESTA CONFIRMADO CON TOMAS

void Compute_equilibria(struct sim_parameters *sim, struct population_params *pop,
                        double pneq,
                        double pceq)
{
    double k_decay = sim->k_decay;
    double k_consumption = sim->k_consumption;
    double source_oxygen = sim->source_oxygen;
    double survival_rate = sim->survival_rate;
    double death_rate = pop->death_rate;
    double tau_p = pop->tau_p;
    double p6_over_p3 = sim->p6_over_p3;
    double a_minus = pop->a_minus;

    // printf("survival rate inside compute_equilibria: %lf\n", survival_rate);

    double ccritico = typical_oxy * severe_hypoxia * (c_cr(p6_over_p3) / c_cr(1));
    // printf("c critico inside compute_equilibria: %lf\n", ccritico);

    double inside_log = 2 * survival_rate / (1 + death_rate * tau_p);
    if (inside_log <= 0)
    {
        fprintf(stderr, "Error: log argument <= 0 in Compute_equilibria\n");
        pceq = -1;
        pneq = -1;
        return;
    }

    pceq = ccritico * (1 + pow(log(inside_log) / (death_rate * a_minus), -1 / beta_oxy));
    printf("c equilibrio inside compute_equilibria: %lf\n", pceq);

    if (pceq == 0 || k_consumption == 0)
    {
        printf("oxy eq %lf \n", pceq);
        printf("k_consumption %lf \n", k_consumption);

        fprintf(stderr, "Error: division by zero in hola Compute_equilibria\n");
        pneq = -1;
        return;
    }
    pneq = (source_oxygen - k_decay * (pceq)) / (k_consumption * (pceq));
    // printf("pneq %lf \n", pneq);
    // pceq = 1.0;
    // pneq = 1.0;
    // printf("n_equilibria inside compute_equilibria: %lf\n", pneq);
} // end compute equilibria

// Data output handling
void Print_Vector_Double(FILE *OUTPUT_DATA, // where to print the stuff
                         char *output_path, // where is that file located
                         int iteration,     // current iteration of the method
                         long vector_size, double *vector) {

  char extension[5] = ".txt";
  char tag[7] = "";
  long slot;

  itoa(iteration, tag);
  strcat(output_path, tag);
  strcat(output_path, extension);

  if ((OUTPUT_DATA = fopen(output_path, "w")) == NULL) {
    fprintf(stderr, "Error: output file could not be opened\n");
    exit(1);
  };
  // print the stuff:
  for (slot = 0; slot < vector_size - 1; slot++) {
    fprintf(OUTPUT_DATA, "%.10lf\n", vector[slot]);
  };
  fprintf(OUTPUT_DATA, "%.10lf", vector[slot]);

  // close the file
  fclose(OUTPUT_DATA);

}; // end Print_Vector

void Check_for_extra_memory(struct age_structure **StochasticAges,
                            long n_xslots) {

  long i;
  for (i = 0; i < n_xslots; i++) {

    if ((StochasticAges[i]->size_allocated_memory) -
            (StochasticAges[i]->ncells) <=
        2 // MEMORY_GAP*0.5
    ) {
      printf("Falta memoria: %ld %ld %ld \n", i,
             (StochasticAges[i]->size_allocated_memory),
             (StochasticAges[i]->ncells));
      // allocate more memory
      if (((StochasticAges[i]->age_distribution) = (double *)realloc(
               (StochasticAges[i]->age_distribution),
               sizeof(double) * ((StochasticAges[i]->size_allocated_memory) +
                                 MEMORY_BATCH))) == NULL) {
        fprintf(stderr, "Error, memory could not be assigned \n");
        exit(1);
      };
      (StochasticAges[i]->size_allocated_memory) +=
          MEMORY_BATCH; // BUG que creaba segmentation fault (en Febrero 2023)
                        // El no añadir esta linea
    }; // end outer if
  }; // end for

}; // end check for eztra memory


//To use the quicksort in stdlib
int cmpfunc (const void * a, const void * b) 
{ 
    return ( *(double*)b - *(double*)a); //to sort from ascending to descending
};


void Compute_subdomains(double *density_of_individuals, int n_xslots,
                        double threshold, int **deterministic_slots,
                        int **stochastic_slots, int *n_detslots,
                        int *n_stochslots, int *interfaceIndex) {
  // Find the interface: thinitie first index where the value is not greater than the
  // threshold.
  printf("Computing subdomains \n"); 
  int iface = -1;
  for (int i = 0; i < n_xslots; i++) {
    if (density_of_individuals[i] <= threshold) {
      iface = i-1;
      break;
    }
  }
  printf("The interface index is %d \n", iface); 
  // If no interface is found, then all elements are greater than the threshold.
  *interfaceIndex = (iface == -1) ? n_xslots : iface;

  // // The indices before the interface (0 to interfaceIndex-1) belong to the
  // deterministic group. int countGreater = *interfaceIndex +1 ;
  // // The indices after the interface (interfaceIndex+1 to n_xslots-1) belong
  // to the stochastic group. int countSmaller = (iface == -1) ? 0 : (n_xslots -
  // iface-1);
  int countGreater = (iface == -1) ? n_xslots : (*interfaceIndex + 1);
  int countSmaller = (iface == -1) ? 0 : (n_xslots - *interfaceIndex);

  *n_detslots = countGreater;
  *n_stochslots = countSmaller;


  // Allocate memory for the indices arrays.
 
  // Allocate memory for deterministic and stochastic population arrays.
  *deterministic_slots = (int *)malloc(countGreater * sizeof(double));
  *stochastic_slots = (int *)malloc(countSmaller * sizeof(double));


  if (*deterministic_slots == NULL || *stochastic_slots == NULL) {
    printf("Memory allocation error\n");
    exit(1);
  }
//   if (
//     *deterministic_population == NULL || *stochastic_population == NULL) {
//   printf("Memory allocation error\n");
//   exit(1);
// }

  // Fill deterministic_slots with indices 0 to interfaceIndex-1
  // and fill deterministic_population with corresponding inputArray values.

  for (int i = 0; i < countGreater; i++) {
  
    (*deterministic_slots)[i] = i;
    
    // (*deterministic_population)[i] =
    //     density_of_individuals[(*deterministic_slots)[i]];
  }

  // Fill stochastic_slots with indices from interfaceIndex+1 to n_xslots-1
  // and fill stochastic_population with corresponding inputArray values.

  for (int i = 0; i < countSmaller; i++) {


    (*stochastic_slots)[i] = (*interfaceIndex) + i;
    // (*stochastic_population)[i] =
    //     density_of_individuals[(*stochastic_slots)[i]];
  }
};

double Get_Eigenvalue(double *threshold, long xslot, double death_rate,
                      double tau_p, // deprecated
                      double survival_rate) {

  double aux = 0.0;
  double eigenvalue = 0.0;
  int i = 0;

  // Newton's procedure

  if (threshold[xslot] >= INFINITE_TIME) {
    eigenvalue = -death_rate;
  } else {
    do {
      eigenvalue = aux;

      aux = eigenvalue -
            (eigenvalue + death_rate + 1) *
                (threshold[xslot] * (eigenvalue + death_rate) +
                 log(1 + eigenvalue + death_rate) - log(2 * survival_rate)) /
                (1 + threshold[xslot] * (eigenvalue + death_rate + 1));

      i++;
    } while ((fabs(aux - eigenvalue) > TOL) && (i < 7));
    eigenvalue = aux;

  }; // end if-else

  return (eigenvalue);

}; // end Get_Eigenvalue

double Get_Single_Eigenvalue(double threshold, double death_rate,
                      // double tau_p,//deprecated
                      double survival_rate) {

  double aux = 0.0;
  double eigenvalue = 0.0;
  int i = 0;

  // Newton's procedure

  if (threshold >= INFINITE_TIME) {
    eigenvalue = -death_rate;
  } else {
    do {
      eigenvalue = aux;

      aux = eigenvalue -
            (eigenvalue + death_rate + 1) *
                (threshold * (eigenvalue + death_rate) +
                 log(1 + eigenvalue + death_rate) - log(2 * survival_rate)) /
                (1 + threshold * (eigenvalue + death_rate + 1));

      i++;
    } while ((fabs(aux - eigenvalue) > TOL) && (i < 7));
    eigenvalue = aux;

  }; // end if-else

  return (eigenvalue);

}; // end Get_Eigenvalue

void Output_Setup(char label1[200], char usertag[100], char label2[200], char label_damaged[200], char create_folder[300], char output_path1[200], char output_path2[200], char output_path_damaged[200])
{
    strcat(label1, usertag);
    strcat(label2, usertag);
    strcat(label_damaged, usertag);

    strcat(create_folder, label1);
    system(create_folder);

    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label2);
    system(create_folder);

    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label_damaged);
    system(create_folder);

   
    strcat(label1, "/Out");
    strcpy(output_path1, label1);

    strcat(label2, "/Out");
    strcpy(output_path2, label2);

    strcat(label_damaged, "/Out");
    strcpy(output_path_damaged, label_damaged);

}
void Write_Debug_Info(FILE *MESSAGES,
                      const char *exe_name,
                      const char *init_pop_file,
                      const char *init_oxy_file,
                      const char *pars_pop1_file,
                      const char *pars_pop2_file,
                      const char *pars_sim_file,
                      struct sim_parameters *sim,
                      struct population_params *pop1,
                      struct population_params *pop2)
{
    fprintf(MESSAGES, "# Debug info:\n\n");

    fprintf(MESSAGES, "# Data generated with the following executable: %s\n", exe_name);
    fprintf(MESSAGES, "# Initial condition file (population ages): %s\n", init_pop_file);
    fprintf(MESSAGES, "# Initial condition file (oxygen): %s\n", init_oxy_file);
    fprintf(MESSAGES, "# Population 1 parameters file: %s\n", pars_pop1_file);
    fprintf(MESSAGES, "# Population 2 parameters file: %s\n", pars_pop2_file);
    fprintf(MESSAGES, "# Simulation parameters file: %s\n\n", pars_sim_file);

    fprintf(MESSAGES, "# Default unit system: S.I. (seconds, meters, moles)\n");
    fprintf(MESSAGES, "# Let X = space, T = time, M = quantity of substance\n\n");

    // --- Parámetros globales de la simulación ---
    fprintf(MESSAGES, "# --- SIMULATION PARAMETERS ---\n");
    fprintf(MESSAGES, "# Grid step (delta_x): %.6lf X\n", sim->delta_x);
    fprintf(MESSAGES, "# Time step (delta_t): %.6lf T\n", sim->delta_t);
    fprintf(MESSAGES, "# Total simulation time (t_total): %.6lf T\n", sim->tStop);
    fprintf(MESSAGES, "# Number of spatial grid points: %ld\n", sim->n_xslots);
    fprintf(MESSAGES, "# Number of output files: %ld\n\n", sim->n_files);

    fprintf(MESSAGES, "# Oxygen parameters:\n");
    fprintf(MESSAGES, "#   k_decay: %.10lf T^-1\n", sim->k_decay);
    fprintf(MESSAGES, "#   k_consumption: %.10lf X T^-1 M^-1\n", sim->k_consumption);
    fprintf(MESSAGES, "#   source_oxygen: %.10lf M X^-1 T^-1\n", sim->source_oxygen);
    fprintf(MESSAGES, "#   diff_coef_oxygen: %.10lf X^2/T\n\n", sim->diff_coef_oxygen);
    // fprintf(MESSAGES, "#  ceq=%.10lf M X^-1\n", sim->c_eq);

    fprintf(MESSAGES, "# Therapy parameters:\n");
    fprintf(MESSAGES, "#   therapy_interval: %.4lf T\n", sim->therapy_interval);
    fprintf(MESSAGES, "#   therapy_duration: %.4lf T\n", sim->therapy_duration);
    fprintf(MESSAGES, "#   survival_fraction: %.4lf\n\n", sim->survival_fraction);
    fprintf(MESSAGES, "#   therapy dose: %.4lf\n\n", sim->therapy_dose);

    // --- Población 1 ---
    fprintf(MESSAGES, "# --- POPULATION 1 PARAMETERS ---\n");
    fprintf(MESSAGES, "# Diffusion coefficient: %.10lf X^2/T\n", pop1->diff_coef);
    fprintf(MESSAGES, "# Death rate: %.10lf T^-1\n", pop1->death_rate);
    fprintf(MESSAGES, "# a_minus: %.10lf T\n", pop1->a_minus);
    fprintf(MESSAGES, "# tau_p: %.10lf T\n", pop1->tau_p);
    // fprintf(MESSAGES, "#neq=%lf M X^-1, ceq=%.10lf M X^-1\n", pop1->n_eq, pop1->c_eq);

    // --- Población 2 ---
    fprintf(MESSAGES, "# --- POPULATION 2 PARAMETERS ---\n");
    fprintf(MESSAGES, "# Diffusion coefficient: %.10lf X^2/T\n", pop2->diff_coef);
    fprintf(MESSAGES, "# Death rate: %.10lf T^-1\n", pop2->death_rate);
    fprintf(MESSAGES, "# a_minus: %.10lf T\n", pop2->a_minus);
    fprintf(MESSAGES, "# tau_p: %.10lf T\n", pop2->tau_p);
    // fprintf(MESSAGES, "#neq=%lf M X^-1, ceq=%.10lf M X^-1\n", pop2->n_eq, pop2->c_eq);

    fprintf(MESSAGES, "# End of debug info.\n\n");
}
