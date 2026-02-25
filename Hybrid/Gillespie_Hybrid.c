

#include "Header.h"

// SUBROUTINES

void Initialize_propensities_hybrid(struct sim_parameters *params, struct population_params *pop, 
              struct population_params *popDam,
                                    struct age_structure **StochasticAges,struct age_structure **StochasticAgesDamaged, 
                                    double *oxygen_concentration, int *stochSlots, int **stochastic_slots, double *division_threshold)
{

  int i, ref_index;
  // double *division_threshold;
  struct sim_parameters *p;

  double death_rate;
  // double tau_p;
  // double p6_over_p3;
  // double aplus;
  double diff_coef_pop;
  // double survival_rate;
  long n_xslots;
  int n_stochSlots = *stochSlots;
  p = (struct sim_parameters *)params;
  death_rate = (p->death_rate_hat);
  // tau_p=(p->tau_p);
  // aplus=(p->aplus);
  // p6_over_p3=(p->p6_over_p3);
  diff_coef_pop = (p->diff_coef_eff);
  // survival_rate=(p->survival_rate);
  n_xslots = (p->n_xslots);

  // if ((division_threshold = (double *)malloc(sizeof(double) * n_xslots)) ==
  //     NULL) {
  //   fprintf(stderr, "Error, memory could not be assigned \n");
  //   exit(1);
  // };

  // Compute_division_threshold(p, division_threshold, oxygen_concentration,
  //                            n_xslots - 1);
  // printf("The stochastic slots are the following \n");
  //                             printf("%d \n", n_stochSlots);
  //                             printf("natalia \n");
  //                             printf("first stoch slot %d \n", (*stochastic_slots)[0]);
  //                             printf("second stoch slot %d \n", (*stochastic_slots)[1]);
  // for (size_t i = 0; i < n_stochSlots; i++)
  // {
  //   printf("%d \n", (*stochastic_slots)[i]);
  // }

  // loop through the structure array
  for (i = 0; i < n_stochSlots; i++)
  {

    // determining division index
    ref_index = 0; // no cell committed to divide

    while (
        ((StochasticAges[(*stochastic_slots)[i]]->age_distribution)[ref_index] >=
         division_threshold[(*stochastic_slots)[i]]) &&
        (ref_index < (StochasticAges[(*stochastic_slots)[i]]->ncells)))
    { // to avoid slipping out of
      // range into the garbage
      ref_index++;
    };

    (StochasticAges[(*stochastic_slots)[i]]->ncells_ready_to_divide) = ref_index;
    // substract 1 to get the vector index of the youngest cell ready to divide
    // that would be -1 for no cells commited to divide

    // Set all propensities
    // 0=birth, 1=death, 2=left diffusion, 3=right diffusion
    (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[BIRTH] =
        (StochasticAges[(*stochastic_slots)[i]]->ncells_ready_to_divide); // tau_p;
    (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[DEATH] =
        (StochasticAges[(*stochastic_slots)[i]]->ncells) * death_rate;
    if ((*stochastic_slots)[i] == (*stochastic_slots)[0])
    { // cannot diffuse to the left at the left end
      (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF] = 0.0;
    }
    else
    {
      (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF] =
          (StochasticAges[(*stochastic_slots)[i]]->ncells) * diff_coef_pop;
    };
    if ((*stochastic_slots)[i] == (*stochastic_slots)[n_stochSlots - 1])
    { // cannot diffuse to the right at the right end
      (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF] = 0.0;
    }
    else
    {
      (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF] =
          (StochasticAges[(*stochastic_slots)[i]]->ncells) * diff_coef_pop;
    };

  }; // end spatial for

  printf("end of initialise propensities \n");

}; // end Initialize_propensities
// void Initialize_propensities_hybrid(struct sim_parameters *params,
//   struct age_structure **StochasticAges,
//   double *oxygen_concentration, int *n_stochSlots,
//   int **stochastic_slots, double *division_threshold) {
// printf("Inside Initialize_propensities_hybrid \n");

// int i, ref_index;
// struct sim_parameters *p;

// double death_rate;
// double diff_coef_pop;
// long n_xslots;

// p = (struct sim_parameters *)params;
// death_rate = (p->death_rate_hat);
// diff_coef_pop = (p->diff_coef_eff);
// n_xslots = (p->n_xslots);

// // Debug print for parameters
// printf("death_rate: %f, diff_coef_pop: %f, n_xslots: %ld\n", death_rate, diff_coef_pop, n_xslots);

// // Loop through the stochastic slots
// for (i = 0; i < *n_stochSlots; i++) {
// printf("Inside loop iteration %d, stochastic_slots[%d]: %d\n", i, i, (*stochastic_slots)[i]);

// // Check if the index is valid
// if ((*stochastic_slots)[i] < 0 || (*stochastic_slots)[i] >= n_xslots) {
// printf("Error: invalid stochastic slot index: %d\n", (*stochastic_slots)[i]);
// continue; // Skip this iteration if the index is out of bounds
// }

// // Check if StochasticAges[(*stochastic_slots)[i]] is not NULL
// if (StochasticAges[(*stochastic_slots)[i]] == NULL) {
// printf("Error: StochasticAges[%d] is NULL\n", (*stochastic_slots)[i]);
// continue; // Skip this iteration if the structure is not initialized
// }

// // Debug print for StochasticAges structure
// printf("StochasticAges[%d]: %p\n", (*stochastic_slots)[i], StochasticAges[(*stochastic_slots)[i]]);

// // Check if the age_distribution is initialized
// if (StochasticAges[(*stochastic_slots)[i]]->age_distribution == NULL) {
// printf("Error: age_distribution is NULL for StochasticAges[%d]\n", (*stochastic_slots)[i]);
// continue;
// }

// ref_index = 0; // no cell committed to divide

// // Debug print before the while loop
// printf("Before while loop, ref_index: %d, ncells: %d\n", ref_index,
// StochasticAges[(*stochastic_slots)[i]]->ncells);

// // Check the bounds of ref_index to avoid out-of-range access
// while ((StochasticAges[(*stochastic_slots)[i]]->age_distribution)[ref_index] >= division_threshold[(*stochastic_slots)[i]] &&
// ref_index < (StochasticAges[(*stochastic_slots)[i]]->ncells)) {
// printf("While loop, ref_index: %d\n", ref_index);
// ref_index++;
// }

// // Ensure ref_index does not exceed ncells
// if (ref_index >= (StochasticAges[(*stochastic_slots)[i]]->ncells)) {
// printf("Warning: ref_index exceeded ncells for StochasticAges[%d]. Setting to ncells_ready_to_divide = -1\n", (*stochastic_slots)[i]);
// ref_index = -1;
// }

// (StochasticAges[(*stochastic_slots)[i]]->ncells_ready_to_divide) = ref_index;

// // Debug print for the propensities
// printf("StochasticAges[%d]->ncells_ready_to_divide: %d\n", (*stochastic_slots)[i], ref_index);

// // Set all propensities
// // 0=birth, 1=death, 2=left diffusion, 3=right diffusion
// if (ref_index != -1) {  // If there are cells ready to divide
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[BIRTH] =
// (StochasticAges[(*stochastic_slots)[i]]->ncells_ready_to_divide);
// } else {
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[BIRTH] = 0.0;
// }

// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[DEATH] =
// (StochasticAges[(*stochastic_slots)[i]]->ncells) * death_rate;

// if ((*stochastic_slots)[i] == 0) { // cannot diffuse to the left at the left end
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF] = 0.0;
// } else {
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF] =
// (StochasticAges[(*stochastic_slots)[i]]->ncells) * diff_coef_pop;
// }

// if ((*stochastic_slots)[i] == *n_stochSlots - 1) { // cannot diffuse to the right at the right end
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF] = 0.0;
// } else {
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF] =
// (StochasticAges[(*stochastic_slots)[i]]->ncells) * diff_coef_pop;
// }

// // Debug print for propensity vector
// printf("Propensities for StochasticAges[%d]: BIRTH: %f, DEATH: %f, LDIFF: %f, RDIFF: %f\n",
// (*stochastic_slots)[i],
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[BIRTH],
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[DEATH],
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF],
// (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF]);
// }

// printf("End of Initialize_propensities_hybrid\n");
// }

// void Initialize_propensities_hybrid(struct sim_parameters *params,
//                                     struct age_structure **StochasticAges,
//                                     double *oxygen_concentration,
//                                     int *n_stochSlots, int **stochastic_slots,
//                                     double *division_threshold) {
//   printf("Inside Initialize_propensities_hybrid \n");

//   int i, ref_index;
//   struct sim_parameters *p;

//   double death_rate;
//   double diff_coef_pop;
//   long n_xslots;

//   p = (struct sim_parameters *)params;
//   death_rate = (p->death_rate_hat);
//   diff_coef_pop = (p->diff_coef_eff);
//   n_xslots = (p->n_xslots);

//   // Debug print for parameters
//   printf("death_rate: %f, diff_coef_pop: %f, n_xslots: %ld\n", death_rate,
//          diff_coef_pop, n_xslots);

//   // Loop through the stochastic slots
//   for (i = 0; i < *n_stochSlots; i++) {
//     printf("Inside loop iteration %d, stochastic_slots[%d]: %d\n", i, i,
//            (*stochastic_slots)[i]);

//     // Check if the index is valid
//     if ((*stochastic_slots)[i] < 0 || (*stochastic_slots)[i] >= n_xslots) {
//       printf("Error: invalid stochastic slot index: %d\n",
//              (*stochastic_slots)[i]);
//       continue; // Skip this iteration if the index is out of bounds
//     }

//     // Check if StochasticAges[(*stochastic_slots)[i]] is not NULL
//     if (StochasticAges[(*stochastic_slots)[i]] == NULL) {
//       printf("Error: StochasticAges[%d] is NULL\n", (*stochastic_slots)[i]);
//       continue; // Skip this iteration if the structure is not initialized
//     }

//     // Debug print for StochasticAges structure
//     printf("StochasticAges[%d]: %p\n", (*stochastic_slots)[i],
//            StochasticAges[(*stochastic_slots)[i]]);

//     // Check if the age_distribution is initialized
//     if (StochasticAges[(*stochastic_slots)[i]]->age_distribution == NULL) {
//       printf("Error: age_distribution is NULL for StochasticAges[%d]\n",
//              (*stochastic_slots)[i]);
//       continue;
//     }

//     ref_index = 0; // no cell committed to divide

//     // Check the bounds of ref_index to avoid out-of-range access
//     while (
//         (StochasticAges[(*stochastic_slots)[i]]->age_distribution)[ref_index] >=
//             division_threshold[(*stochastic_slots)[i]] &&
//         ref_index < (StochasticAges[(*stochastic_slots)[i]]->ncells)) {
//       ref_index++;
//     }

//     // Ensure ref_index does not exceed ncells
//     if (ref_index >= (StochasticAges[(*stochastic_slots)[i]]->ncells)) {
//       printf("Warning: ref_index exceeded ncells for StochasticAges[%d]. "
//              "Setting to ncells_ready_to_divide = -1\n",
//              (*stochastic_slots)[i]);
//       ref_index = -1;
//     }

//     (StochasticAges[(*stochastic_slots)[i]]->ncells_ready_to_divide) = ref_index;

//     // Debug print for the propensities
//     printf("StochasticAges[%d]->ncells_ready_to_divide: %d\n",
//            (*stochastic_slots)[i], ref_index);

//     // Set all propensities
//     // 0=birth, 1=death, 2=left diffusion, 3=right diffusion
//     (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[BIRTH] =
//         (StochasticAges[(*stochastic_slots)[i]]->ncells_ready_to_divide);
//     (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[DEATH] =
//         (StochasticAges[(*stochastic_slots)[i]]->ncells) * death_rate;

//     if ((*stochastic_slots)[i] ==
//         0) { // cannot diffuse to the left at the left end
//       (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF] = 0.0;
//     } else {
//       (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF] =
//           (StochasticAges[(*stochastic_slots)[i]]->ncells) * diff_coef_pop;
//     }

//     if ((*stochastic_slots)[i] ==
//         *n_stochSlots - 1) { // cannot diffuse to the right at the right end
//       (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF] = 0.0;
//     } else {
//       (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF] =
//           (StochasticAges[(*stochastic_slots)[i]]->ncells) * diff_coef_pop;
//     }

//     // Debug print for propensity vector
//     printf("Propensities for StochasticAges[%d]: BIRTH: %f, DEATH: %f, LDIFF: "
//            "%f, RDIFF: %f\n",
//            (*stochastic_slots)[i],
//            (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[BIRTH],
//            (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[DEATH],
//            (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[LDIFF],
//            (StochasticAges[(*stochastic_slots)[i]]->propensity_vector)[RDIFF]);
//   }

//   printf("End of Initialize_propensities_hybrid\n");
// }

double Compute_total_propensity(struct age_structure **StochasticAges,
                                int *n_xslots, int **stochastic_slots)
{

  long i = 0;
  double total_propensity = 0.0;

  for (i = 0; i < *n_xslots; i++)
  {
    total_propensity = total_propensity +
                       (StochasticAges[(*stochastic_slots)[i]]
                            ->propensity_vector)[BIRTH] // birth
                       + (StochasticAges[(*stochastic_slots)[i]]
                              ->propensity_vector)[DEATH] // death
                       + (StochasticAges[(*stochastic_slots)[i]]
                              ->propensity_vector)[LDIFF] // left_diffusion
                       + (StochasticAges[(*stochastic_slots)[i]]
                              ->propensity_vector)[RDIFF]; // right_diffusion
  };

  // if (total_propensity <= 0.0) {
  //   fprintf(stderr, "Error: nonpositive propensity computed at time t=...\n");
  //   fprintf(stderr, "Aborting execution\n");
  //   exit(1);
  // };
  printf("total propensity %lf \n", total_propensity);
  return (total_propensity);

}; // end Compute_total_propensity

void Determine_event(struct sim_parameters *params,struct population_params *pop, struct population_params *popDam, long *pfiring_slot,
                     int *pfiring_reaction, long *pfiring_cell,
                     struct age_structure **StochasticAges,   struct age_structure **StochasticAgesDamaged,
                     double fraction_of_total_propensity, int *n_StochSlots,
                     int **stochastic_slots)
{
  int s = 0; // index into the stochastic_slots array
  int j =
      0;                                      // reaction tag: 0=birth, 1=death, 2=left diffusion, 3=right diffusion
  long current_slot = (*stochastic_slots)[s]; // current stochastic slot index
  double sum = 0.0;

  // Initialize with the first reaction propensity of the first stochastic slot.
  sum = (StochasticAges[current_slot]->propensity_vector)[0];

  // First pass: determine firing_slot and firing_reaction using only stochastic
  // slots.
  while (sum < fraction_of_total_propensity)
  {
    j++;
    if (j == NUMBER_OF_REACTIONS)
    {
      s++;
      if (s >= *n_StochSlots)
      {
        fprintf(stderr, "Error: fraction_of_total_propensity exceeds total "
                        "stochastic propensities\n");
        exit(1);
      }
      current_slot = (*stochastic_slots)[s];
      j = 0;
    }
    sum += (StochasticAges[current_slot]->propensity_vector)[j];
  }

  *pfiring_slot = current_slot; // compartment where reaction takes place
  *pfiring_reaction = j;        // reaction tag

  // Second pass: determine firing_cell in the chosen stochastic slot.
  sum -= (StochasticAges[current_slot]->propensity_vector)[j];

  switch (j)
  {
  case BIRTH: // birth reaction
  {
    long k = 0;
    sum += 1.0; // adjust as needed (e.g., divide by tau_p if applicable)
    while (sum < fraction_of_total_propensity)
    {
      k++;
      sum += 1.0;
    }
    if (k >= (StochasticAges[current_slot]->ncells_ready_to_divide))
    {
      fprintf(stderr, "Error determining firing_cell (birth)\n");
      exit(1);
    }
    *pfiring_cell = k;
  }
  break;

  case DEATH: // death reaction
  {
    long k = 0;
    double death_rate = params->death_rate_hat;
    sum += death_rate;
    while (sum < fraction_of_total_propensity)
    {
      k++;
      sum += death_rate;
    }
    if (k >= (StochasticAges[current_slot]->ncells))
    {
      fprintf(stderr, "Error determining firing_cell (death)\n");
      exit(1);
    }
    *pfiring_cell = k;
  }
  break;

  case LDIFF: // left diffusion reaction
  {
    long k = 0;
    double diff_coef_pop = params->diff_coef_eff;
    sum += diff_coef_pop;
    while (sum < fraction_of_total_propensity)
    {
      k++;
      sum += diff_coef_pop;
    }
    if (k >= (StochasticAges[current_slot]->ncells))
    {
      fprintf(stderr, "Error determining firing_cell (left diffusion)\n");
      exit(1);
    }
    *pfiring_cell = k;
  }
  break;

  case RDIFF: // right diffusion reaction
  {
    long k = 0;
    double diff_coef_pop = params->diff_coef_eff;
    sum += diff_coef_pop;
    while (sum < fraction_of_total_propensity)
    {
      k++;
      sum += diff_coef_pop;
    }
    if (k >= (StochasticAges[current_slot]->ncells))
    {
      fprintf(stderr, "Error determining firing_cell (right diffusion)\n");
      exit(1);
    }
    *pfiring_cell = k;
  }
  break;

  default:
    fprintf(stderr, "Unexpected reaction type in Determine_event\n");
    exit(1);
  }
}

void Advance_ages(struct age_structure **StochasticAges, long n_xslots,
                  double tau)
{

  long i, j;

  for (i = 0; i < n_xslots; i++)
  {
    for (j = 0; j < (StochasticAges[i]->ncells); j++)
    {
      (StochasticAges[i]->age_distribution)[j] += tau;
    };
  };

}; // end Advance_ages

void Remove_cell(double *vector, long location, long n_elements)
{

  long i;

  for (i = location; i < n_elements - 1; i++)
  {
    vector[i] = vector[i + 1];
  };
  vector[n_elements - 1] = -1.0; // hope this failsafe works for the age
                                 // threshold recomputation issues
  // Anyhow, this should be controlled somewhere else (uncontrolled access to
  // garbage)

  // NOTE: we do not update n_elements here. This should be done within the
  // calling routine

}; // end Remove_cell

void Insert_cell(double *vector, double age, long n_elements)
{

  long i;

  i = n_elements;
  while ((age > vector[i - 1]) && (i >= 1))
  {
    // printf("oki ");
    vector[i] = vector[i - 1];
    // printf("doki\n");
    i--;
  };
  vector[i] = age;

  // NOTE: we do not update n_elements here. This should be done within the
  // calling routine

}; // end Insert_cell

// Birth propensities and thresholds are not updated here, but in the specific
// subroutine
void Handle_event(struct sim_parameters *params,
                  struct age_structure **StochasticAges, long firing_slot,
                  int firing_reaction, long firing_cell, double *ncells_per_slot,
                  double r3, double *dividingCellAge, double *dyingCellAge,
                  int *stochSlots, int **stochastic_slots)
{

  double age_aux;

  struct sim_parameters *p;

  double death_rate;
  double diff_coef_pop;
  double survival_rate;
  long n_xslots;

  p = (struct sim_parameters *)params;
  death_rate = (p->death_rate_hat);
  diff_coef_pop = (p->diff_coef_eff);
  survival_rate = (p->survival_rate);
  n_xslots = (p->n_xslots);
  FILE *OUTPUT_DATA;
  char output_path_ages[200] = "DividingCellsAges";
  int n_stochSlots = *stochSlots;
  switch (firing_reaction)
  {

  case BIRTH: // birth 0
              //  NABP: save the age of the dividing cell
    // printf("The dividing cell is at age %lf\n",
    // (StochasticAges)[firing_slot]->age_distribution[firing_cell]);
    // fprintf(ageDividingCellFile,
    // "%lf\n",(StochasticAges)[firing_slot]->age_distribution[firing_cell]);
    *dividingCellAge =
        (StochasticAges)[firing_slot]->age_distribution[firing_cell];

    if (r3 > survival_rate)
    { // dividing cell is killed by therapy

      // Implementación alternativa: olvidar esto
      // y multiplicar la ratio de nacimiento por F_S

      // remove dying cell
      Remove_cell((StochasticAges[firing_slot]->age_distribution), firing_cell,
                  (StochasticAges[firing_slot]->ncells));

      (StochasticAges[firing_slot]->ncells)--;
      (ncells_per_slot[firing_slot])--;

      // update 3 propensities
      (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
      if (firing_slot > (*stochastic_slots)[0])
      {
        (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -=
            diff_coef_pop;
      };
      if (firing_slot < (*stochastic_slots)[n_stochSlots - 1])
      {
        (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -=
            diff_coef_pop;
      };

    } // end if (case of death by therapy)
    else
    { // dividing cell proceeds as usual

      // remove dividing cell (no cambiar ncells aqui)
      Remove_cell((StochasticAges[firing_slot]->age_distribution), firing_cell,
                  (StochasticAges[firing_slot]->ncells));

      // insert two new cells with zero age
      // AQUI NOS DA UNA VIOLACION DE SEGMENTO
      // LA AMPLIACION DE MEMORIA NO DEBE ESTAR FUNCIONANDO BIEN
      // Pero si el buffer es muy grande no da problema (no hay necesidad de
      // ampliar memoria) ALTERNATIVA: HACER LAS COMPROBACIONES DEL REALLOC AQUI
      // EN VEZ DE EN LA RUTINA PRINCIPAL Y TAMBIÉN EN LAS PARTES SIMILARES
      // CORRESPONDIENTES A DIFUSION

      (StochasticAges[firing_slot]
           ->age_distribution)[(StochasticAges[firing_slot]->ncells) - 1] = 0.0;
      (StochasticAges[firing_slot]
           ->age_distribution)[(StochasticAges[firing_slot]->ncells)] = 0.0;
      // Es supuestamente equivalente a...
      // Insert_cell((StochasticAges[firing_slot]->age_distribution),
      //         0.0,
      //       (StochasticAges[firing_slot]->ncells-1));
      // Insert_cell((StochasticAges[firing_slot]->age_distribution),
      //         0.0,
      //       (StochasticAges[firing_slot]->ncells));

      (StochasticAges[firing_slot]->ncells)++;
      (ncells_per_slot[firing_slot])++;

      // update 3 propensities
      (StochasticAges[firing_slot]->propensity_vector)[DEATH] += death_rate;
      if (firing_slot > (*stochastic_slots)[0])
      {
        (StochasticAges[firing_slot]->propensity_vector)[LDIFF] +=
            diff_coef_pop;
      };
      if (firing_slot < (*stochastic_slots)[n_stochSlots - 1])
      {
        (StochasticAges[firing_slot]->propensity_vector)[RDIFF] +=
            diff_coef_pop;
      };

    }; // end else (usual birth)

    break;

  //////
  ///////////////
  case DEATH: // death 1
    *dyingCellAge =
        (StochasticAges)[firing_slot]->age_distribution[firing_cell];

    // remove dying cell
    Remove_cell((StochasticAges[firing_slot]->age_distribution), firing_cell,
                (StochasticAges[firing_slot]->ncells));

    (StochasticAges[firing_slot]->ncells)--;
    (ncells_per_slot[firing_slot])--;

    // update 3 propensities
    (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
    if (firing_slot > (*stochastic_slots)[0])
    {
      (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -= diff_coef_pop;
    };
    if (firing_slot < (*stochastic_slots)[n_stochSlots - 1])
    {
      (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -= diff_coef_pop;
    };

    break;

  //////
  ////////////////////////
  case LDIFF: // left_diffusion 2

    // remove moving cell
    age_aux = (StochasticAges[firing_slot]->age_distribution)[firing_cell];
    Remove_cell((StochasticAges[firing_slot]->age_distribution), firing_cell,
                (StochasticAges[firing_slot]->ncells));

    (StochasticAges[firing_slot]->ncells)--;
    (ncells_per_slot[firing_slot])--;

    // insert at new destination
    Insert_cell((StochasticAges[firing_slot - 1]->age_distribution), age_aux,
                (StochasticAges[firing_slot - 1]->ncells));

    (StochasticAges[firing_slot - 1]->ncells)++;
    (ncells_per_slot[firing_slot - 1])++;

    // update 3+3 propensities (careful with boundaries)
    (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
    (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -= diff_coef_pop;
    if (firing_slot < (*stochastic_slots)[n_stochSlots - 1])
    {
      (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -= diff_coef_pop;
    }; // TO CORRECT (why??)
    (StochasticAges[firing_slot - 1]->propensity_vector)[DEATH] += death_rate;
    if (firing_slot > (*stochastic_slots)[1])
    {
      (StochasticAges[firing_slot - 1]->propensity_vector)[LDIFF] +=
          diff_coef_pop;
    };
    (StochasticAges[firing_slot - 1]->propensity_vector)[RDIFF] +=
        diff_coef_pop;

    break;

  //////
  /////////////////////////
  case RDIFF: // right_diffusion 3

    // remove moving cell
    age_aux = (StochasticAges[firing_slot]->age_distribution)[firing_cell];
    Remove_cell((StochasticAges[firing_slot]->age_distribution), firing_cell,
                (StochasticAges[firing_slot]->ncells));

    (StochasticAges[firing_slot]->ncells)--;
    (ncells_per_slot[firing_slot])--;

    // insert at new destination
    Insert_cell((StochasticAges[firing_slot + 1]->age_distribution), age_aux,
                (StochasticAges[firing_slot + 1]->ncells));

    (StochasticAges[firing_slot + 1]->ncells)++;
    (ncells_per_slot[firing_slot + 1])++;

    // update 3+3 propensities (careful with boundaries)
    (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
    (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -= diff_coef_pop;
    (StochasticAges[firing_slot + 1]->propensity_vector)[DEATH] += death_rate;
    (StochasticAges[firing_slot + 1]->propensity_vector)[LDIFF] +=
        diff_coef_pop;

    if (firing_slot > (*stochastic_slots[0]))
    {
      (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -= diff_coef_pop;
    };

    if (firing_slot < (*stochastic_slots)[n_stochSlots - 2])
    {
      (StochasticAges[firing_slot + 1]->propensity_vector)[RDIFF] +=
          diff_coef_pop;
    };

    break;

  ////////
  default:
    printf("We should not have entered here when handling firing event\n");
    exit(1);

  }; // end switch
  // fclose(ageDividingCellFile);

}; // end Handle_event

void Update_birth_issues(struct sim_parameters *params,
                         struct age_structure **StochasticAges,
                         double *oxygen_concentration)
{

  long i, ref_index;
  double *division_threshold;

  struct sim_parameters *p;

  // double tau_p;
  // double p6_over_p3;
  // double aplus;
  long n_xslots;

  p = (struct sim_parameters *)params;
  // tau_p=(p->tau_p);
  // aplus=(p->aplus);
  // p6_over_p3=(p->p6_over_p3);
  n_xslots = (p->n_xslots);

  if ((division_threshold = (double *)malloc(sizeof(double) * n_xslots)) ==
      NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  };

  // Recompute division threshold
  Compute_division_threshold(p, division_threshold, oxygen_concentration,
                             n_xslots - 1);

  // loop through the structure array
  for (i = 0; i < n_xslots; i++)
  {

    // printf("loc=%ld, ag1s_dyn=%lf\n",i,division_threshold[i]);

    // determining division index
    ref_index = 0; // means no cell committed to divide

    while (
        ((StochasticAges[i]->age_distribution)[ref_index] >=
         division_threshold[i]) &&
        (ref_index < (StochasticAges[i]->ncells)))
    { // to avoid slipping out of
      // range into the garbage
      ref_index++;
    };

    (StochasticAges[i]->ncells_ready_to_divide) = ref_index;
    // substract 1 to get the vector index of the youngest cell ready to divide
    // that would be -1 for no cells commited to divide

    // Reset birth propensities
    (StochasticAges[i]->propensity_vector)[BIRTH] =
        (StochasticAges[i]->ncells_ready_to_divide); // /tau_p;

  }; // end spatial for

  free(division_threshold);

}; // end Update_birth_issues
