

#include "Header.h"

// SUBROUTINES

void Initialize_propensities(struct sim_parameters *sim, struct population_params *pop1,
                             struct population_params *pop2,
                             struct age_structure **StochasticAges, struct age_structure **StochasticAgesDamaged,
                             double *oxygen_concentration)
{

  long i, ref_index, ref_index_damaged;
  double *division_threshold, *division_threshold_damaged;
  // struct sim_parameters *p;
  // struct sim_parameters *p_damaged;
  double death_rate;
  double tau_p;
  double death_rate_damaged;
  // double p6_over_p3;
  // double aplus;
  double diff_coef_pop;
  double diff_coef_pop_damaged;
  // double survival_rate;
  long n_xslots;

  // p = (struct sim_parameters *)params;
  // p_damaged = (struct sim_parameters *)paramsDamaged;
  death_rate = (pop1->death_rate_hat);
  death_rate_damaged = (pop2->death_rate_hat);

  tau_p = (pop1->tau_p);
  // aplus=(p->aplus);
  // p6_over_p3=(p->p6_over_p3);
  diff_coef_pop = (pop1->diff_coef_eff);
  diff_coef_pop_damaged = (pop2->diff_coef_eff);
  // survival_rate=(p->survival_rate);
  n_xslots = (sim->n_xslots);

  if ((division_threshold = (double *)malloc(sizeof(double) * n_xslots)) == NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  };
  if ((division_threshold_damaged = (double *)malloc(sizeof(double) * n_xslots)) == NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  };

  Compute_division_threshold(sim, pop1,
                             division_threshold,
                             oxygen_concentration,
                             n_xslots - 1);
  Compute_division_threshold(sim, pop2,
                             division_threshold_damaged,
                             oxygen_concentration,
                             n_xslots - 1);
  // loop through the structure array
  for (i = 0; i < n_xslots; i++)
  {

    // determining division index
    ref_index = 0; // no cell committed to divide
    ref_index_damaged = 0;
    while (((StochasticAges[i]->age_distribution)[ref_index] >= division_threshold[i]) && (ref_index < (StochasticAges[i]->ncells)))
    { // to avoid slipping out of range into the garbage
      ref_index++;
    };
    while (((StochasticAgesDamaged[i]->age_distribution)[ref_index_damaged] >= division_threshold_damaged[i]) && (ref_index_damaged < (StochasticAgesDamaged[i]->ncells)))
    { // to avoid slipping out of range into the garbage
      ref_index_damaged++;
    };

    (StochasticAges[i]->ncells_ready_to_divide) = ref_index;
    // printf("ref index %ld\n", ref_index); 
    // printf("division threshold %f\n", division_threshold[0]); 
    (StochasticAgesDamaged[i]->ncells_ready_to_divide) = ref_index_damaged;

    // substract 1 to get the vector index of the youngest cell ready to divide
    // that would be -1 for no cells commited to divide

    // Set all propensities
    // 0=birth, 1=death, 2=left diffusion, 3=right diffusion
    if (ref_index != 0)
    {
      printf("ref index %.10ld", ref_index);
    }
    if (ref_index_damaged != 0)
    {
      printf("ref index damaged %.10ld", ref_index);
    }

    (StochasticAges[i]->propensity_vector)[BIRTH] = (StochasticAges[i]->ncells_ready_to_divide);
    (StochasticAges[i]->propensity_vector)[DEATH] = (StochasticAges[i]->ncells) * death_rate;
    if (i == 0)
    { // cannot diffuse to the left at the left end
      (StochasticAges[i]->propensity_vector)[LDIFF] = 0.0;
    }
    else
    {
      (StochasticAges[i]->propensity_vector)[LDIFF] = (StochasticAges[i]->ncells) * diff_coef_pop;
    };
    if (i == n_xslots - 1)
    { // cannot diffuse to the right at the right end
      (StochasticAges[i]->propensity_vector)[RDIFF] = 0.0;
    }
    else
    {
      (StochasticAges[i]->propensity_vector)[RDIFF] = (StochasticAges[i]->ncells) * diff_coef_pop;
    };

    // Damaged cells:

    StochasticAgesDamaged[i]->propensity_vector[BIRTH] = 0.0; //(StochasticAgesDamaged[i]->ncells_ready_to_divide); // or small rate if allowed
    StochasticAgesDamaged[i]->propensity_vector[DEATH] = (StochasticAgesDamaged[i]->ncells) * death_rate_damaged; // or small rate
    StochasticAgesDamaged[i]->propensity_vector[LDIFF] = (i == 0) ? 0 : (StochasticAgesDamaged[i]->ncells * diff_coef_pop_damaged);
    StochasticAgesDamaged[i]->propensity_vector[RDIFF] = (i == n_xslots - 1) ? 0 : (StochasticAgesDamaged[i]->ncells * diff_coef_pop_damaged);

  }; // end spatial for

  free(division_threshold);
  free(division_threshold_damaged);
  printf("End of initialize propensities \n"); 

}; // end Initialize_propensities

double Compute_total_propensity(struct age_structure **StochasticAges, struct age_structure **StochasticAgesDamaged,
                                long n_xslots)
{

  long i = 0;
  double total_propensity = 0.0;

  for (i = 0; i < n_xslots; i++)
  {
    total_propensity = total_propensity + (StochasticAges[i]->propensity_vector)[BIRTH]                                       // birth
                       + (StochasticAges[i]->propensity_vector)[DEATH]                                                        // death
                       + (StochasticAges[i]->propensity_vector)[LDIFF]                                                        // left_diffusion
                       + (StochasticAges[i]->propensity_vector)[RDIFF] 
                       + (StochasticAgesDamaged[i]->propensity_vector)[BIRTH] // birth
                       + (StochasticAgesDamaged[i]->propensity_vector)[DEATH]                                                 // death
                       + (StochasticAgesDamaged[i]->propensity_vector)[LDIFF]                                                 // left_diffusion
                       + (StochasticAgesDamaged[i]->propensity_vector)[RDIFF];                                                // right_diffusion
  };
  // printf("total propensity %lf \n", total_propensity); 
  if (total_propensity <= 0.0)
  {
    fprintf(stderr, "Error: nonpositive propensity computed at time t=...\n");
    fprintf(stderr, "Aborting execution\n");
    exit(1);
  };

  return (total_propensity);

}; // end Compute_total_propensity
// void Determine_event(struct sim_parameters *params,
//                      struct sim_parameters *paramsDamaged,
//                      long *pfiring_slot,
//                      int *pfiring_reaction,     // 0 = BIRTH, ..., 3 = RDIFF
//                      long *pfiring_cell,
//                      int *pfiring_population,   // 1 o 2
//                      struct age_structure **StochasticAges,
//                      struct age_structure **StochasticAgesDamaged,
//                      double fraction_of_total_propensity)
// {
//     const int N_REACTIONS = 4;  // BIRTH, DEATH, LDIFF, RDIFF
//     const int TOTAL_REACTIONS = 2 * N_REACTIONS;

//     long i = 0;
//     int j = 0;
//     double sum = StochasticAges[0]->propensity_vector[0];

//     // 1️⃣ Encontrar qué evento ocurre recorriendo propensiones acumuladas
//     while (sum < fraction_of_total_propensity) {
//         j++;
//         if (j == TOTAL_REACTIONS) {
//             i++;
//             j = 0;
//         }

//         if (j < N_REACTIONS) {
//             sum += StochasticAges[i]->propensity_vector[j];
//         } else {
//             sum += StochasticAgesDamaged[i]->propensity_vector[j - N_REACTIONS];
//         }
//     }

//     *pfiring_slot = i;

//     // 2️⃣ Determinar población y reacción
//     if (j < N_REACTIONS) {
//         *pfiring_population = 1;
//         *pfiring_reaction = j;
//     } else {
//         *pfiring_population = 2;
//         *pfiring_reaction = j - N_REACTIONS;
//     }
//     printf("firing pop %d \n", *pfiring_population);
//     // 3️⃣ Datos auxiliares
//     struct sim_parameters *p = (*pfiring_population == 1) ? params : paramsDamaged;
//     struct age_structure *ages = (*pfiring_population == 1)
//                                    ? StochasticAges[i]
//                                    : StochasticAgesDamaged[i];
//     double death_rate = p->death_rate_hat;
//     double diff_coef = p->diff_coef_eff;
//       if (*pfiring_population == 2)
//     {
//       printf("reaction in damaged pop \n");
//       printf(" the reaction is %d \n", *pfiring_reaction);
//     }

//     // 4️⃣ Calcular r_local
//     double propensity = ages->propensity_vector[*pfiring_reaction];
//     double r_local = fraction_of_total_propensity - (sum - propensity);

//     long k = -1;
//     switch (*pfiring_reaction) {
//     case BIRTH:
//         k = (long)(r_local);  // birth weight is 1.0 per cell
//         if (k >= ages->ncells_ready_to_divide) {
//             fprintf(stderr, "Error: índice de célula inválido (BIRTH)\n");
//             exit(1);
//         }
//         break;

//     case DEATH:
//         k = (long)(r_local / death_rate);
//         if (k >= ages->ncells) {
//             fprintf(stderr, "Error: índice de célula inválido (DEATH)\n");
//             exit(1);
//         }
//         break;

//     case LDIFF:
//     case RDIFF:
//         k = (long)(r_local / diff_coef);
//         if (k >= ages->ncells) {
//             fprintf(stderr, "Error: índice de célula inválido (DIFF)\n");
//             exit(1);
//         }
//         break;

//     default:
//         fprintf(stderr, "Error: índice de reacción desconocido (%d)\n", *pfiring_reaction);
//         exit(1);
//     }

//     *pfiring_cell = k;
//     // if (*pfiring_population == 2)
//     // {
//       printf("firing cell is %ld \n", *pfiring_cell);
//     // }

// }

void Determine_event(struct sim_parameters *sim, struct population_params *params,
                     struct population_params *paramsDamaged,
                     long *pfiring_slot,
                     int *pfiring_reaction, // 0 = BIRTH, ..., 3 = RDIFF
                     long *pfiring_cell,
                     int *pfiring_population, // 1 o 2
                     struct age_structure **StochasticAges,
                     struct age_structure **StochasticAgesDamaged,
                     double fraction_of_total_propensity)
{
  long i = 0; // posición espacial
  int j = 0;  // índice global de reacción (0 a 7)
  long k = 0; // índice de célula
  double sum = 0.0;
  int n_xslots = (sim->n_xslots); 
  // 1️⃣ Buscar qué reacción ocurre (por índice global j ∈ [0,7])
  sum = (StochasticAges[0]->propensity_vector)[0];

  while (sum < fraction_of_total_propensity)
  {
    j++;
    if (j == NUMBER_OF_POPULATIONS*NUMBER_OF_REACTIONS)
    { // 8 reacciones totales
      i++;
      j = 0; // vuelves a mirar la primera reacccion en la siguiente casilla 
    }

    if (j < NUMBER_OF_REACTIONS)
    {
      // sum += StochasticAges[i]->propensity_vector[j];
      double prop = StochasticAges[i]->propensity_vector[j];
      // if (prop > 0) sum += prop;
      if (prop <0)
      {
        fprintf(stderr, "Error: Negative propensity in Determine Event \n");
      }
      
      sum += prop; 
    }
    else
    {
      // sum += StochasticAgesDamaged[i]->propensity_vector[j - 4];
      double prop = StochasticAgesDamaged[i]->propensity_vector[j-NUMBER_OF_REACTIONS];
      // if (prop > 0) sum += prop;
      if (prop <0)
      {
        fprintf(stderr, "Error: Negative propensity in Determine Event \n");
      }
      
      sum += prop; 
    }
  }
  // aqui ya sabemos la reaccion y la casilla donde sucedera


  *pfiring_slot = i;
  // printf("firing slot is %ld \n", i);
  // Determinar de qué población es
  if (j < NUMBER_OF_REACTIONS)
  {
    *pfiring_population = 1;
    *pfiring_reaction = j; // 0 a 3
  }
  else
  {
    // printf("reaccion en dañada\n"); 
    *pfiring_population = 2; 
    *pfiring_reaction =j - NUMBER_OF_REACTIONS; // también 0 a 3
  }
  // printf("firing reaction %d \n", *pfiring_population); 
  struct population_params *p = (*pfiring_population == 1) ? params : paramsDamaged;

  double death_rate = p->death_rate_hat;
  double diff_coef = p->diff_coef_eff;
  // if (*pfiring_population == 2)
  // {
  //   // printf("reaction in damaged pop \n");
  //   // printf(" the reaction is %d \n", *pfiring_reaction);
  // }

  // 3️⃣ Determinar qué célula de esa población realiza el evento
  struct age_structure *ages = (*pfiring_population == 1)
                                   ? StochasticAges[i]
                                   : StochasticAgesDamaged[i];

  sum -= ages->propensity_vector[*pfiring_reaction];
  // if (*pfiring_population == 2)
  // {
  //   // printf("natalia \n");
  //   // printf("sum: %lf \n", sum);
  //   // printf(" fraction of total prop: %lf \n", fraction_of_total_propensity);
  //   // printf("dif coef: %.20lf \n", diff_coef);
  // }
  // printf("firing reaction is %d \n", *pfiring_reaction);
  // printf("firing pop is %d \n", *pfiring_population);


  // este bucle es para buscar la celula que sufre la reaccion 

  switch (*pfiring_reaction)
  {
  case BIRTH:
    // printf("REACTION IS BIRTH \n "); 
    k = 0;
    sum += 1.0;
    while (sum < fraction_of_total_propensity)
    {
      k++;
      sum += 1.0; // ESTO HABRÍA QUE CAMBIARLO SI EL TAU_P DE LAS DAÑADAS ES OTRO Y QUEREMOS QUE HAYA PROLIFERACION DE LAS DAÑADAS
    }
    if (k >= ages->ncells_ready_to_divide)
    {
      // printf("ages - > ncells ready to divide %ld \n", ages ->ncells_ready_to_divide);
      fprintf(stderr, "Error: índice de célula inválido (BIRTH) en poblacion %d \n", *pfiring_reaction);
      exit(1);
    }
    *pfiring_cell = k;
    break;

  case DEATH:
    // printf("REACTION IS DEATH \n "); 


    k = 0;
    sum += death_rate;
    while (sum < fraction_of_total_propensity)
    {
      k++;
      // printf("death hola \n");
      sum += death_rate;
    }
    if (k >= ages->ncells)
    {
      // fprintf(stderr, "Error: índice de célula inválido (DEATH) with population %d and death rate is %lf\n index k is %ld, n cells is %ld, fraction of total propensity is %lf, sum is %lf \n", *pfiring_population, death_rate, k, ages->ncells, fraction_of_total_propensity, sum);
      exit(1);
    }
    *pfiring_cell = k;
    break;

  case LDIFF:
  case RDIFF:
    // printf("REACTION IS LDIF OR RDIF \n "); 

    k = 0;
    sum += diff_coef;

    while (sum < fraction_of_total_propensity)
    {
      k++;
      sum += diff_coef;
      // printf("si \n");
    }
    if (k >= ages->ncells)
    {
      // printf("diff hola \n");
      fprintf(stderr, "Error: índice de célula inválido (DIFF)\n");
      exit(1);
    }
    *pfiring_cell = k;
    break;

  default:
    fprintf(stderr, "Error: índice de reacción desconocido (%d)\n", *pfiring_reaction);
    exit(1);
  }
  // printf("end of determine event \n");
}

void Advance_ages(struct age_structure **StochasticAges,
                  long n_xslots,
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

void Remove_cell(double *vector,
                 long location,
                 long n_elements)
{

  long i;

  for (i = location; i < n_elements - 1; i++)
  {
    vector[i] = vector[i + 1];
  };
  vector[n_elements - 1] = -1.0; // hope this failsafe works for the age threshold recomputation issues
  // Anyhow, this should be controlled somewhere else (uncontrolled access to garbage)

  // NOTE: we do not update n_elements here. This should be done within the calling routine

}; // end Remove_cell

void Insert_cell(double *vector,
                 double age,
                 long n_elements)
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

  // NOTE: we do not update n_elements here. This should be done within the calling routine

}; // end Insert_cell

// Birth propensities and thresholds are not updated here, but in the specific subroutine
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
                  double *dividingCellAge, double *dyingCellAge)
{

  // double age_aux;

  // struct sim_parameters *p;

  // double death_rate;
  // double diff_coef_pop;
  // double survival_rate;
  // long n_xslots;

  // p = (struct sim_parameters *)params;
  // death_rate = (p->death_rate_hat);
  // diff_coef_pop = (p->diff_coef_eff);
  // survival_rate = (p->survival_rate);
  // n_xslots = (p->n_xslots);
  // FILE *OUTPUT_DATA;
  // char output_path_ages[200] = "DividingCellsAges";
  double death_rate_damaged; 
  // Selección de estructuras y parámetros según población
  struct population_params *p = (firing_population == 1) ? params : paramsDamaged;
  struct age_structure **StochasticAges = (firing_population == 1) ? StochasticAgesT : StochasticAgesDamaged;
  long *ncells_per_slot = (firing_population == 1) ? ncellsT : ncells_damaged;
  double death_rate = p->death_rate_hat;
  death_rate_damaged = (paramsDamaged->death_rate_hat); 
  double diff_coef_pop = p->diff_coef_eff;
  double survival_rate = sim->survival_rate;
  long n_xslots = sim->n_xslots;
  double fraction_damaged = sim->damaged_fraction;
  struct age_structure *ages = StochasticAgesT[firing_slot];

  double age_aux;

  switch (firing_reaction)
  {
  
  case BIRTH: // birth 0
              //  NABP: save the age of the dividing cell
    // printf("The dividing cell is at age %lf\n", (StochasticAges)[firing_slot]->age_distribution[firing_cell]);
    // fprintf(ageDividingCellFile, "%lf\n",(StochasticAges)[firing_slot]->age_distribution[firing_cell]);
    // printf("###########BIRTH########### \n");
    *dividingCellAge = (StochasticAges)[firing_slot]->age_distribution[firing_cell];
    if (firing_population==2)
    {
       printf("una celula dañada se quiere dividir \n"); 
    }
    
    if (r3 > survival_rate & firing_population == 1)
    {
      // printf("birth \n"); 
      // printf("therapy is acting \n");
      if (r4 < fraction_damaged)
      {
        // printf("nace una dañada \n");

        age_aux = ages->age_distribution[firing_cell];
        Remove_cell(ages->age_distribution, firing_cell, ages->ncells);
        ages->ncells--;
        ncells_per_slot[firing_slot]--;
        

        Insert_cell(StochasticAgesDamaged[firing_slot]->age_distribution,
                    age_aux, StochasticAgesDamaged[firing_slot]->ncells);
        StochasticAgesDamaged[firing_slot]->ncells++;
        ncells_damaged[firing_slot]++;

        // actualizar propensities en ambas poblaciones
        ages->propensity_vector[DEATH] -= death_rate;
        if (firing_slot > 0)
          ages->propensity_vector[LDIFF] -= diff_coef_pop;
        if (firing_slot < n_xslots - 1)
          ages->propensity_vector[RDIFF] -= diff_coef_pop;


        StochasticAgesDamaged[firing_slot]->propensity_vector[DEATH] += death_rate_damaged;
          
        if (firing_slot > 0)
          StochasticAgesDamaged[firing_slot]->propensity_vector[LDIFF] += diff_coef_pop;
        // printf("diff coeff %lf \n",StochasticAgesDamaged[firing_slot]->propensity_vector[LDIFF]);
        // printf(" firing slot %ld \n", firing_slot);
        if (firing_slot < n_xslots - 1)
          StochasticAgesDamaged[firing_slot]->propensity_vector[RDIFF] += diff_coef_pop;
      }
      else
      {
        // printf("therapy \n");
        // Implementación alternativa: olvidar esto
        // y multiplicar la ratio de nacimiento por F_S
        // Si una celula va a morir, quiza se añade
        // remove dying cell
        Remove_cell((StochasticAges[firing_slot]->age_distribution),
                    firing_cell,
                    (StochasticAges[firing_slot]->ncells));

        (StochasticAges[firing_slot]->ncells)--;
        (ncells_per_slot[firing_slot])--;

        // update 3 propensities
        (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
        if (firing_slot > 0)
        {
          (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -= diff_coef_pop;
        };
        if (firing_slot < n_xslots - 1)
        {
          (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -= diff_coef_pop;
        };
      }
    } // end if (case of death by therapy)
    else
    { // dividing cell proceeds as usual
      // printf("therapy is not acting \n");
      // printf("no therapy \n");

      // remove dividing cell (no cambiar ncells aqui)
      if (firing_population==2)
      {
        printf("Una celula dañada se esta dividiendo \n"); 
      }
      
      Remove_cell((StochasticAges[firing_slot]->age_distribution),
                  firing_cell,
                  (StochasticAges[firing_slot]->ncells));

      // insert two new cells with zero age
      // AQUI NOS DA UNA VIOLACION DE SEGMENTO
      // LA AMPLIACION DE MEMORIA NO DEBE ESTAR FUNCIONANDO BIEN
      // Pero si el buffer es muy grande no da problema (no hay necesidad de ampliar memoria)
      // ALTERNATIVA: HACER LAS COMPROBACIONES DEL REALLOC AQUI EN VEZ DE EN LA RUTINA PRINCIPAL
      // Y TAMBIÉN EN LAS PARTES SIMILARES CORRESPONDIENTES A DIFUSION

      (StochasticAges[firing_slot]->age_distribution)[(StochasticAges[firing_slot]->ncells) - 1] = 0.0;
      (StochasticAges[firing_slot]->age_distribution)[(StochasticAges[firing_slot]->ncells)] = 0.0;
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
      if (firing_slot > 0)
      {
        (StochasticAges[firing_slot]->propensity_vector)[LDIFF] += diff_coef_pop;
      };
      if (firing_slot < n_xslots - 1)
      {
        (StochasticAges[firing_slot]->propensity_vector)[RDIFF] += diff_coef_pop;
      };

    }; // end else (usual birth)

    break;

  //////
  ///////////////
  case DEATH: // death 1
    // printf("death \n");
    *dyingCellAge = (StochasticAges)[firing_slot]->age_distribution[firing_cell];

    // remove dying cell
    Remove_cell((StochasticAges[firing_slot]->age_distribution),
                firing_cell,
                (StochasticAges[firing_slot]->ncells));

    (StochasticAges[firing_slot]->ncells)--;
    (ncells_per_slot[firing_slot])--;

    // update 3 propensities
    (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
    if (firing_slot > 0)
    {
      (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -= diff_coef_pop;
    };
    if (firing_slot < n_xslots - 1)
    {
      (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -= diff_coef_pop;
    };

    break;


  ////////////////////////
  case LDIFF: // left_diffusion 2
    // printf("ldiff\n");
    // remove moving cell
    // if (firing_population==2)
    // {
    //   printf("the firing cell is %ld \n", firing_cell);
    // }

    age_aux = (StochasticAges[firing_slot]->age_distribution)[firing_cell];
    Remove_cell((StochasticAges[firing_slot]->age_distribution),
                firing_cell,
                (StochasticAges[firing_slot]->ncells));

    (StochasticAges[firing_slot]->ncells)--;
    (ncells_per_slot[firing_slot])--;

    // insert at new destination
    Insert_cell((StochasticAges[firing_slot - 1]->age_distribution),
                age_aux,
                (StochasticAges[firing_slot - 1]->ncells));

    (StochasticAges[firing_slot - 1]->ncells)++;
    (ncells_per_slot[firing_slot - 1])++;

    // update 3+3 propensities (careful with boundaries)
    (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
    (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -= diff_coef_pop;
    if (firing_slot < n_xslots - 1)
    {
      (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -= diff_coef_pop;
    }; // TO CORRECT (why??)
    (StochasticAges[firing_slot - 1]->propensity_vector)[DEATH] += death_rate;
    if (firing_slot > 1)
    {
      (StochasticAges[firing_slot - 1]->propensity_vector)[LDIFF] += diff_coef_pop;
    };
    (StochasticAges[firing_slot - 1]->propensity_vector)[RDIFF] += diff_coef_pop;

    break;

  //////
  /////////////////////////
  case RDIFF: // right_diffusion 3
    // printf("rdiff\n");
    // remove moving cell
    age_aux = (StochasticAges[firing_slot]->age_distribution)[firing_cell];
    Remove_cell((StochasticAges[firing_slot]->age_distribution),
                firing_cell,
                (StochasticAges[firing_slot]->ncells));

    (StochasticAges[firing_slot]->ncells)--;
    (ncells_per_slot[firing_slot])--;

    // insert at new destination
    Insert_cell((StochasticAges[firing_slot + 1]->age_distribution),
                age_aux,
                (StochasticAges[firing_slot + 1]->ncells));

    (StochasticAges[firing_slot + 1]->ncells)++;
    (ncells_per_slot[firing_slot + 1])++;

    // update 3+3 propensities (careful with boundaries)
    (StochasticAges[firing_slot]->propensity_vector)[DEATH] -= death_rate;
    if (firing_slot > 0)
    {
      (StochasticAges[firing_slot]->propensity_vector)[LDIFF] -= diff_coef_pop;
    };
    (StochasticAges[firing_slot]->propensity_vector)[RDIFF] -= diff_coef_pop;
    (StochasticAges[firing_slot + 1]->propensity_vector)[DEATH] += death_rate;
    (StochasticAges[firing_slot + 1]->propensity_vector)[LDIFF] += diff_coef_pop;
    if (firing_slot < n_xslots - 2)
    {
      (StochasticAges[firing_slot + 1]->propensity_vector)[RDIFF] += diff_coef_pop;
    };

    break;

  ////////
  default:
    printf("We should not have entered here when handling firing event\n");
    exit(1);

  }; // end switch
  // fclose(ageDividingCellFile);

}; // end Handle_event

void Update_birth_issues(struct sim_parameters *sim,
                          struct population_params *pop, 
                         struct age_structure **StochasticAges,
                         double *oxygen_concentration)
{

  long i, ref_index;
  double *division_threshold;

  // struct sim_parameters *p;

  // double tau_p;
  // double p6_over_p3;
  // double aplus;
  long n_xslots;

  // p = (struct sim_parameters *)params;
  // tau_p=(p->tau_p);
  // aplus=(p->aplus);
  // p6_over_p3=(p->p6_over_p3);
  n_xslots = (sim->n_xslots);

  if ((division_threshold = (double *)malloc(sizeof(double) * n_xslots)) == NULL)
  {
    fprintf(stderr, "Error, memory could not be assigned \n");
    exit(1);
  };

  // Recompute division threshold
  Compute_division_threshold(sim, pop,
                             division_threshold,
                             oxygen_concentration,
                             n_xslots - 1);

  // loop through the structure array
  for (i = 0; i < n_xslots; i++)
  {

    // printf("loc=%ld, ag1s_dyn=%lf\n",i,division_threshold[i]);

    // determining division index
    ref_index = 0; // means no cell committed to divide

    while (((StochasticAges[i]->age_distribution)[ref_index] >= division_threshold[i]) && (ref_index < (StochasticAges[i]->ncells)))
    { // to avoid slipping out of range into the garbage
      ref_index++;
    };
    (StochasticAges[i]->ncells_ready_to_divide) = ref_index;
    // substract 1 to get the vector index of the youngest cell ready to divide
    // that would be -1 for no cells commited to divide

    // Reset birth propensities
    (StochasticAges[i]->propensity_vector)[BIRTH] = (StochasticAges[i]->ncells_ready_to_divide); // /tau_p;

  }; // end spatial for

  free(division_threshold);

}; // end Update_birth_issues
