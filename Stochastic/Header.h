

#define positive_part(A) ((A) > 0.0 ? (A) : 0.0)
#define min(A, B) ((A) < (B) ? (A) : (B))

#define max(A, B) ((A) < (B) ? (B) : (A))
#define INFINITE_TIME 1000000000000000000.0 // A time instant we will hopefully never reach
#define N_OUTPUTS 100                       // We may check this from the input files instead
#define TOL 1e-10                           // Para controlar Newton
#define MEMORY_BATCH 50000                  // 100 //memory margin
#define MEMORY_GAP 3
#define NUMBER_OF_REACTIONS 4 // 1=birth, 2=death, 3= left_diff, 4=right_diff (substract 1 for vector indices)
#define NUMBER_OF_POPULATIONS 2 // tumour and damaged 
#define DAMAGED_FRACTION 0.6

// Some system constants
#define c_0 1.1
#define r_cr 1.004
#define aminus 216591 // 327458.1053764686 //76591// 8.5 HORAS EN SEGUNDOS //8250 era el valor primitivo (uds. desconocidas)
#define aminus_damaged 316591
// #define typical_oxy 0.00001 //Valor tipico de la concentracion del oxigeno, INVENTADO
// Medido en moles por metro
#define typical_oxy 1
#define beta_oxy 0.2
#define severe_hypoxia 0.01 // 1% del valor tipico

// Some functions determining division rates
#define c_cr(x) (1.0 - 0.4 * log((0.51 + (1.0 - 1.0 / (1.0 - 0.45185 / (x * x))) / 2.0) / 0.0085))
//(1.0-0.4*log(1.0/0.017*(2.02-1.0/(1.0-0.45185/(x*x)))))

// Gillespie tags
#define BIRTH 0
#define DEATH 1
#define LDIFF 2
#define RDIFF 3



// #define DAY_SEC 150
// #define HOUR_SEC 30
#define DAY_SEC 86400
// #define DAY_SEC 1
#define HOUR_SEC 3600
// #define HOUR_SEC 62.5
#define THERAPY_INTERVAL (1.0 * DAY_SEC)  // therapy every 2 days
#define THERAPY_DURATION (1.0 * HOUR_SEC) // 4 hours session of threapy

// LIBRARIES

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_blas.h>

// STRUCTS

struct age_structure
{ // one for each spatial slot
    double *age_distribution;
    long ncells;
    long size_allocated_memory;
    long ncells_ready_to_divide; // ready_to_divide_index;
    double propensity_vector[NUMBER_OF_REACTIONS];
    /*0=birth, 1=death, 2=left diffusion, 3=right diffusion*/
};

// struct sim_parameters{
//     double death_rate_hat; //dimensionless
//     double tau_p; //dimensional (recoprocal of birth rate), SI units
//     double p6_over_p3; //ratio of p's
//     double diff_coef_pop; //dimensional, SI units, MAYBE NOT NEEDED
//     double survival_rate;
//     double aplus; //DEPRECATED
//     double aminus_hat; //dimensionless
//     double k_decay_hat;
//     double k_consumption_hat; //dimensionless
//     double source_oxygen_hat; ///dimensionless
//     double diff_coef_oxygen; //dimensional, SI units, MAYBE NOT NEEDED
//     double diff_coefs_ratio; //dimensionless, for the adimensional oxygen evolution
//     double diff_coef_eff; //dimensionless, for the adimensional population evolution
//     long n_xslots;
//     double Delta_x_hat; //dimensionless
//     double Delta_t_hat; //dimensionless
//     double critical_oxy_hat; //c_crit del modelo de ciclo celular, adimensional
//     double typical_lengthscale; //dimensional, SI units
//     double CFL_number; //dimensionless time (check again)
//     double fraction_damaged;
// };
struct sim_parameters
{
    // --- GLOBAL PARAMETERS ---
    double delta_x; // spatial step (dimensional)
    double delta_t; // time step (dimensional)
    long n_xslots;  // number of spatial slots
    long initial_slots;
    double CFL_number; // stability control (dimensionless)
    double Delta_x_hat;
    double Delta_t_hat;
    double tStop;
    long n_files;

    // --- OXYGEN PARAMETERS ---
    double k_decay;           // dimensional decay rate
    double k_consumption;     // dimensional consumption rate
    double source_oxygen;     // source term
    double diff_coef_oxygen;  // oxygen diffusion coefficient
    double diff_coefs_ratio;  // Doxygen / Dpopulation
    double k_decay_hat;       // dimensionless decay
    double k_consumption_hat; // dimensionless consumption
    double source_oxygen_hat; // dimensionless source
    double p6_over_p3;        // ratio of model parameters
    double critical_oxy;      // critical oxygen (dimensional)
    double critical_oxy_hat;  // critical oxygen (dimensionless)
    double c_eq;

    // --- FLUX PARAMETERS ---
    long flux_to_m;          // 0 = no flux, 1 = flux from N to M
    double damaged_fraction; // fraction of cells that become damaged

    // --- THERAPY PARAMETERS ---
    double therapy_interval;  // in days
    double therapy_duration;  // in hours
    double survival_fraction; // survival fraction during therapy
    double therapy_dose;      // survival rate
    double survival_rate;     // to compute equations inside functions

    // --- DERIVED OR SECONDARY VALUES ---
    double typical_lengthscale; // typical spatial scale
    double n_eq;

    char simulation_type; // e.g., "therapy-induced damage"
    double aplus;         // deprecated
};

struct population_params
{
    double diff_coef;
    double death_rate;
    double a_minus;
    double tau_p;

    double diff_coef_eff; // diff_coef_hat
    double death_rate_hat;
    double a_minus_hat;

    double n_eq;
    double c_eq;
};

////////////////****************************////////////////////////////////

// SUBROUTINES

///////////////////
// READ FILE

// long Read_Init_Population(
//                           FILE *INITIAL_POPULATION,
//                           struct age_structure ***pStochasticAges,
//                           long **pncells_per_slot,  //lo natural seria long y no double
//                           struct sim_parameters *params,
//                           double *oxygen_concentration
//                           );

long Read_Init_Population(
    FILE *INITIAL_POPULATION,
    struct age_structure ***pStochasticAges,
    long **pncells_per_slot, // lo natural seria long y no double
    struct population_params *params, struct sim_parameters *sim,
    double *oxygen_concentration);
long Read_Init_Space_Oxygen(
    FILE *DATA_FILE,
    double **pinitial_oxygen);

void Read_params_population(struct population_params *params,
                            FILE *PARAMETERS);

void Read_params_sim(struct sim_parameters *sim,
                     FILE *file,
                     double *ptstop,
                     long *pn_files,
                     double *pDelta_x,
                     double *pDelta_t);

///////////////////////
// PDE SOLVER FILE

void EvalOxygen(struct sim_parameters *params,
                double *koxy,                 // rhs readout
                double *oxygen_concentration, // old status oxygen
                long *number_of_cells         // old status population (sum of both ones)
);

void Euler_oxy(struct sim_parameters *params,
               double delta_t,
               long *number_of_cells,
               double *oxygen_concentration);

void GlobalPDE_Handler(struct sim_parameters *params,
                       double tau,
                       double *oxygen_concentration,
                       long *number_of_cells);

//////////////////////
// UTILITIES FILE

void reverse(char s[]);

void itoa(int n,
          char s[]);

int cmpfunc(const void *a, const void *b);

void Print_Vector_Double(
    FILE *OUTPUT_DATA,
    char *output_path,
    int iteration, // Si ponemos char no podemos pasar de 127 ficheros
    long vector_size,
    double *vector);

void Print_Vector_Long(
    FILE *OUTPUT_DATA,
    char *output_path,
    int iteration, // Si ponemos char no podemos pasar de 127 ficheros
    long vector_size,
    long *vector);

void Print_VectorLocation(
    FILE *OUTPUT_DATA,
    char *output_path,
    char iteration,
    long vector_size,
    double *vector);

double Get_Eigenvalue(
    double threshold,
    double death_rate,
    // double tau_p,
    double survival_rate);

double GetMax(
    double *number_of_cells,
    long n_xslot);

double GetMax_Long(long *number_of_cells, long n_xslot);

void Compute_division_threshold(
    struct sim_parameters *sim,
    struct population_params *pop,
    double *division_threshold,   // encoding that info vs spatial location
    double *oxygen_concentration, // current oxygen concentration vs space
    long right_boundary           // rightmost slot entering the computation (aka nslots here)
);

void Check_for_extra_memory(struct age_structure **StochasticAges,
                            long n_xslots);
void Compute_equilibria(struct sim_parameters *sim, struct population_params *pop,
                        double pneq,
                        double pceq);

void Initialize_adimensional_ages(struct sim_parameters *params,
                                  struct age_structure ***pStochasticAges);

///////////////////
// GILLESPIE FILE

// void Initialize_propensities(struct sim_parameters *params,struct sim_parameters *paramsDamaged,
//                              struct age_structure **StochasticAges, struct age_structure **StochasticAgesDamaged,
//                              double *oxygen_concentration);
void Initialize_propensities(struct sim_parameters *sim, struct population_params *pop1,
                             struct population_params *pop2,
                             struct age_structure **StochasticAges, struct age_structure **StochasticAgesDamaged,
                             double *oxygen_concentration);

double Compute_total_propensity(struct age_structure **StochasticAges, struct age_structure **StochasticAgesDamaged,
                                long n_xslots);

// void Determine_event(struct sim_parameters *params,struct sim_parameters *paramsDamaged,
//                      long *pfiring_slot,
//                      int *pfiring_reaction,     // 0 = BIRTH, ..., 3 = RDIFF
//                      long *pfiring_cell,
//                      int *pfiring_population,   // 1 o 2
//                      struct age_structure **StochasticAges,
//                      struct age_structure **StochasticAgesDamaged,
//                      double fraction_of_total_propensity);
void Determine_event(struct sim_parameters *sim, struct population_params *params,
                     struct population_params *paramsDamaged,
                     long *pfiring_slot,
                     int *pfiring_reaction, // 0 = BIRTH, ..., 3 = RDIFF
                     long *pfiring_cell,
                     int *pfiring_population, // 1 o 2
                     struct age_structure **StochasticAges,
                     struct age_structure **StochasticAgesDamaged,
                     double fraction_of_total_propensity);

void Advance_ages(struct age_structure **StochasticAges,
                  long n_xslots,
                  double tau);

void Remove_cell(double *vector,
                 long location,
                 long n_elements);

void Insert_cell(double *vector,
                 double age,
                 long n_elements);

// void Handle_event(struct sim_parameters *params, struct sim_parameters *paramsDamaged,
//                   struct age_structure **StochasticAgesT,
//                       struct age_structure **StochasticAgesDamaged,
//                   long firing_slot,
//                   int firing_reaction,
//                   long firing_cell,
//                   int firing_population,
//                   long *ncellsT,
//                   long *ncells_damaged,
//                   double r3,
//                   double r4,
//                   double *dividingCellAge, double *dyingCellAge);
void Handle_event(struct sim_parameters *sim, struct population_params *params,
                  struct population_params *paramsDamaged,
                  struct age_structure **StochasticAgesT,
                  struct age_structure **StochasticAgesDamaged,
                  long firing_slot,
                  int firing_reaction,
                  long firing_cell,
                  int firing_population,
                  long *ncellsT,
                  long *ncells_damaged,
                  double r3,
                  double r4,
                  double *dividingCellAge, double *dyingCellAge);

// void Update_birth_issues(struct sim_parameters *params,
//                         struct age_structure **StochasticAges,
//                         double *oxygen_concentration
//                         );

void Update_birth_issues(struct sim_parameters *sim,
                         struct population_params *pop,
                         struct age_structure **StochasticAges,
                         double *oxygen_concentration);

void tridiag_neumann0(double alpha, double b,
                      double gamma, long *n_cells, int size, gsl_vector *lower,
                      gsl_vector *main, gsl_vector *upper);

void cn_neumann0(gsl_matrix *A, int size);

void create_diagonal_matrix(gsl_matrix *A, long *diagonal_values, int size);

void CN_oxy(struct sim_parameters *params, double dt, double dx, long *n_cells, double *oxygen_concentration);

// void GlobalPDE_Handler_Implicit(struct sim_parameters *params,
//                 double tau,
//                 double *oxygen_concentration,
//                 long *number_of_cells, long j
//                 );
void GlobalPDE_Handler_Implicit(struct sim_parameters *sim,
                                struct population_params *pop1,
                                struct population_params *pop2,
                                double tau,
                                double *oxygen_concentration,
                                long *number_of_cells, long counter);

void crank_nicolson_step(
    struct sim_parameters *params, double dt, double dx, long *n_cells, double *oxygen_concentration);

int Is_in_therapy(double t, gsl_matrix *therapy_intervals);
void Write_Debug_Info(FILE *MESSAGES,
                      const char *exe_name,
                      const char *init_pop_file,
                      const char *init_oxy_file,
                      const char *pars_pop1_file,
                      const char *pars_pop2_file,
                      const char *pars_sim_file,
                      struct sim_parameters *sim,
                      struct population_params *pop1,
                      struct population_params *pop2);

void Rescale_parameters(struct sim_parameters *sim, struct population_params *pop, double ccr);
gsl_matrix *Therapy_Intervals(double t_total, double t_therapy, double t_interval);
void Output_Setup(char label1[200], char usertag[100], char label2[200], char label_damaged[200], char create_folder[300], char label_flux[200], char label_birthrate[200], char output_path1[200], char output_path2[200], char output_path_damaged[200], char output_path_birthrate[200], char output_path_flux[200]);

