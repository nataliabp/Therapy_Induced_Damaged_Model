


#include "Header.h"





//SUBROUTINES

//with struct
long Read_Init_Population(
                          FILE *INITIAL_POPULATION,
                          struct age_structure ***pStochasticAges,
                          long **pncells_per_slot,  //lo natural seria long y no double
                          struct population_params *params, struct sim_parameters *sim, 
                          double *oxygen_concentration
                          ){

    rewind(INITIAL_POPULATION); 
    long n_spatial_slots=0;
    int c;
    long i,j;

    struct population_params *p;

    double death_rate;
    //double p6_over_p3=1.0;
    double aminus_hat;
    double c_critic;
    double ag1s;
    double survival_rate;

    double partition_function=1.0;
    double threshold=1.0;
    double sampled_age=0.0;
    double eigenvalue=0.0;

    p= (struct population_params *) params;

    death_rate=(p->death_rate_hat);
    //p6_over_p3=(p->p6_over_p3);
    aminus_hat=(p->a_minus_hat);
    c_critic=(sim->critical_oxy_hat);
    survival_rate=(sim->survival_rate);


    int hour; //to use the random number generator
    double r1; //random numbers
   
    hour = time(NULL);
    srand48(hour);


    /*****************/
    
    //Open file & compute number of spatial slots
    while((c=getc(INITIAL_POPULATION))!=EOF){if(c=='\n'){n_spatial_slots++;};};
    n_spatial_slots++; //We DO NOT jump from last line
    rewind(INITIAL_POPULATION);
    printf("n spatial slots is %ld \n", n_spatial_slots); 
    //book dynamic vectors
    if((*pncells_per_slot=(long *) calloc(n_spatial_slots,sizeof(long)))==NULL){
      fprintf(stderr,"Error, memory could not be assigned \n");
        exit(1);
    };
   
    //Read initial number of individuals per slot
    for(i=0;i<n_spatial_slots;i++){

      fscanf(INITIAL_POPULATION,"%ld",*pncells_per_slot+i);
//      if (fscanf(INITIAL_POPULATION, "%ld ", *pncells_per_slot + i) != 1) {
//     fprintf(stderr, "Warning: failed to read population value at index %ld\n", i);
// }
      printf(" reading initial number of individuals %ld, %d\n",*(*pncells_per_slot+i),  fscanf(INITIAL_POPULATION,"%ld",*pncells_per_slot+i)); //debug 04/09/23
    };
    
    
    //declara la estructura donde guardas la info   
    if((*pStochasticAges=(struct age_structure**) 
            calloc(n_spatial_slots,sizeof(struct age_structure*)))==NULL){
        fprintf(stderr,"Error, memory could not be assigned \n");
        exit(1);
    };
    
    FILE *ageDistFile = fopen("age_distribution_output.txt", "w");
    if (ageDistFile == NULL) {
        perror("Error opening file to write age distribution");
        exit(1); // Or handle more gracefully as needed
    }
    printf("Reading %ld spatial slots\n", n_spatial_slots);

    //Main spatial loop
    for(i=0;i<n_spatial_slots;i++){

        //Hay que inicializar cada estructura
        if(((*pStochasticAges)[i]=(struct age_structure *) malloc(sizeof(struct age_structure)))==NULL)
        {
            fprintf(stderr,"Error, memory could not be assigned \n");
            exit(1);
        };

        (((*pStochasticAges)[i])->ncells)=(*pncells_per_slot)[i]; 

        (((*pStochasticAges)[i])->size_allocated_memory)=(*pncells_per_slot)[i]+MEMORY_BATCH;

        if((((*pStochasticAges)[i]->age_distribution)=(double *)
                calloc((*pncells_per_slot)[i]+MEMORY_BATCH,sizeof(double)))==NULL)
        {
            fprintf(stderr,"Error, memory could not be assigned \n");
            exit(1);
        };

        /////////////////////////////////////////
        /*Determining age distribution*/

        //Determine division threshold
        //This is for p6/p3 below threshold (specially when it equals one)
        if(oxygen_concentration[i]<=c_critic){ag1s=INFINITE_TIME;}
        else{ag1s=aminus_hat*pow(oxygen_concentration[i]/c_critic-1,-beta_oxy);};
        // printf("hola \n"); 
        eigenvalue=Get_Eigenvalue(ag1s,
                            death_rate,
                            survival_rate);
        
                            double lambda = death_rate + eigenvalue; 
                        // printf("eigenvalue %lf \n", eigenvalue); 
        if(eigenvalue>TOL-death_rate){//to avoid dividing by zero or close to when computing the normalization
            // partition_function= (1-exp(-ag1s*(eigenvalue+death_rate))/(1+eigenvalue+death_rate))
            //                     /(eigenvalue+death_rate);
            // printf(" \n ag1s %lf\n", ag1s); 
            // printf("eigenvalue %lf \n", eigenvalue); 
            // printf("tol - death rate %lf \n", TOL - death_rate); 
            partition_function =
                (1.0 - exp(-ag1s * (eigenvalue + death_rate))) / ((1.0 + eigenvalue + death_rate) * (eigenvalue + death_rate));
            //threshold=(1-exp(-ag1s*(eigenvalue+death_rate))/(eigenvalue+death_rate))/partition_function;


            threshold = ((1 - exp(-ag1s*(eigenvalue+death_rate))) / (eigenvalue+death_rate)) / partition_function;
            // printf("Threshold %lf \n", threshold); 
            // printf("the partition function is %lf \n ", partition_function); 
            //threshold = 0.8; 
            // printf("the partition function is %lf \n ", partition_function); 
            //This loop to sample the equilibrium age distribution
            for(j=0;j<(*pncells_per_slot)[i];j++){

                r1=drand48();
                // double factorTrunc = 1.0 - exp(-lambda * (ag1s));
                // printf("Age distribution computed using"); 
                // // Muestra la edad usando la fórmula
                // double sampled_age = -1.0 / lambda * log(1.0 - r1 * factorTrunc);

                // printf("numero aleatorio age dist %lf \n", r1); 
                // printf("Old age distribution computation \n"); 
                if(r1<=threshold){
                   sampled_age=-log(1.0-r1*(eigenvalue+death_rate)*partition_function)
                                    /(eigenvalue+death_rate);
                                    //  printf("sampled age %lf \n", sampled_age); 
       
                }

                else{
                    // printf("aquí \n"); 
                   sampled_age=-(log(partition_function*(1-r1)*(1+eigenvalue+death_rate))-ag1s)
                                /(1+eigenvalue+death_rate);
                                printf("sampled age %lf \n", sampled_age); 
                };
                // printf("Sampled age %lf \n", sampled_age); 
                //then write it
                ((*pStochasticAges)[i]->age_distribution)[j]=sampled_age;

            };//end age sampler j-loop
            // printf("first it \n"); 

        } //end if nice case
        else{ //close to zero division, different formulae then
            partition_function=1+ag1s;
            threshold=ag1s/partition_function;
            // printf("Close to 0 division \n"); 
            //This loop to sample the equilibrium age distribution
            for(j=0;j<(*pncells_per_slot)[i];j++){

                r1=drand48();
                if(r1<=threshold){ //Double-check all this!!!!!!
                   sampled_age=r1*partition_function;
                //    printf(" r1 menor que threshold %lf \n", r1);
                //    printf("partition function %lf ", partition_function); 
                   

                }
                else{
                   sampled_age=ag1s-log((1-r1)*partition_function);
                //    printf("r1 mahyor que threshold \n"); 
                };
           
                //then write it
                // printf("sampled age second case %lf\n", sampled_age); 
                ((*pStochasticAges)[i]->age_distribution)[j]=sampled_age;

            };//end age sampler j-loop

        }; //end else strange case
         // Write the sampled age distribution for the current slot to the file
        fprintf(ageDistFile, "Slot %ld Age Distribution:\n", i);

        // printf("Processing slot %ld\n", i);
        // printf("There are %ld\n cells" ,(*pncells_per_slot)[i]); 
        for (j = 0; j < (*pncells_per_slot)[i]; j++) {
            fprintf(ageDistFile, "%lf ", ((*pStochasticAges)[i]->age_distribution)[j]);
        }
        fprintf(ageDistFile, "\n\n"); // Separate slots for readability
        
    };//end spatial i-loop
    
    // fclose(INITIAL_POPULATION);
    fclose(ageDistFile); 
   
    return(n_spatial_slots);
    
};


// long Read_Init_Population(
//     FILE *INITIAL_POPULATION,
//                     struct age_structure ***pStochasticAges,
//                            long **pncells_per_slot,  //lo natural seria long y no double
//                               struct sim_parameters *params,
//                              double *oxygen_concentration) {
  
//   long n_spatial_slots = 0;
//   int c;
//   long i, j;
  
//   struct sim_parameters *p;
  
//   double death_rate;
//   double aminus_hat;
//   double c_critic;
//   double ag1s;
//   double survival_rate;
  
//   double partition_function = 1.0;
//   double threshold = 1.0;
//   double sampled_age = 0.0;
//   double eigenvalue = 0.0;
  
//   double MAX_AGE = 4000.0; // Límite para evitar edades absurdas
//   double MIN_DEATH_RATE = 0.01; // Evita valores demasiado pequeños en death_rate
  
//   p = (struct sim_parameters *)params;
  
//   death_rate = fmax(p->death_rate_hat, MIN_DEATH_RATE);
//   aminus_hat = (p->aminus_hat);
//   c_critic = (p->critical_oxy_hat);
//   survival_rate = (p->survival_rate);
  
//   int hour;
//   double r1;
  
//   hour = time(NULL);
//   srand48(hour);
  
//   // Contar el número de slots espaciales
//   while ((c = getc(INITIAL_POPULATION)) != EOF) {
//     if (c == '\n') {
//       n_spatial_slots++;
//     }
//   }
//   n_spatial_slots++;
//   rewind(INITIAL_POPULATION);
  
//   // Reservar memoria
//   if ((*pncells_per_slot = (long *)calloc(n_spatial_slots, sizeof(long))) == NULL) {
//     fprintf(stderr, "Error, memory could not be assigned \n");
//     exit(1);
//   }
  
//   // Leer el número inicial de células por slot
//   for (i = 0; i < n_spatial_slots; i++) {
//     fscanf(INITIAL_POPULATION, "%ld", *pncells_per_slot + i);
//   }
  
//   // Reservar estructura
//   if ((*pStochasticAges = (struct age_structure **)calloc(n_spatial_slots, sizeof(struct age_structure *))) == NULL) {
//     fprintf(stderr, "Error, memory could not be assigned \n");
//     exit(1);
//   }
  
//   FILE *ageDistFile = fopen("age_distribution_output.txt", "w");
//   if (ageDistFile == NULL) {
//     perror("Error opening file to write age distribution");
//     exit(1);
//   }
  
//   // Bucle principal por cada slot espacial
//   for (i = 0; i < n_spatial_slots; i++) {
//     if (((*pStochasticAges)[i] = (struct age_structure *)malloc(sizeof(struct age_structure))) == NULL) {
//       fprintf(stderr, "Error, memory could not be assigned \n");
//       exit(1);
//     }
  
//     ((*pStochasticAges)[i])->ncells = (*pncells_per_slot)[i];
//     ((*pStochasticAges)[i])->size_allocated_memory = (*pncells_per_slot)[i] + MEMORY_BATCH;
  
//     if ((((*pStochasticAges)[i]->age_distribution) = (double *)calloc(
//              (*pncells_per_slot)[i] + MEMORY_BATCH, sizeof(double))) == NULL) {
//       fprintf(stderr, "Error, memory could not be assigned \n");
//       exit(1);
//     }
  
//     /////////////////////////////////////////
//     /* Determinación de la distribución de edad */
  
//     // Calcular ag1s
//     printf("Slot %ld: Oxygen concentration = %lf, c_critic = %lf\n", i, oxygen_concentration[i], c_critic);
//     if (oxygen_concentration[i] <= c_critic) {
//       ag1s = MAX_AGE;  // Evita INFINITE_TIME
//     } else {
//       ag1s = aminus_hat * pow(oxygen_concentration[i] / c_critic - 1, -beta_oxy);
//     }
  
//     printf("Slot %ld: ag1s = %lf\n", i, ag1s);
  
//     // Calcular eigenvalue
//     eigenvalue = Get_Eigenvalue(ag1s, death_rate, survival_rate);
//     printf("Slot %ld: eigenvalue = %lf\n", i, eigenvalue);
  
//     if (eigenvalue + death_rate < MIN_DEATH_RATE) {
//       eigenvalue = MIN_DEATH_RATE - death_rate;
//     }
  
//     // Evitar valores extremos en partition_function
//     partition_function = (1 - exp(-ag1s * (eigenvalue + death_rate)) / (1 + eigenvalue + death_rate)) /
//                          (eigenvalue + death_rate);
//     partition_function = fmax(partition_function, 1e-6); // Evitar división por cero
//     partition_function = fmin(partition_function, 10.0); // Evitar valores absurdamente altos
  
//     // Calcular threshold
//     threshold = (1 - exp(-ag1s * (eigenvalue + death_rate)) / (eigenvalue + death_rate)) / partition_function;
//     threshold = fmin(threshold, 0.9); // Limitar threshold
//     printf("Slot %ld: threshold = %lf, partition_function = %lf\n", i, threshold, partition_function);
  
//     // Muestreo de edades
//     for (j = 0; j < (*pncells_per_slot)[i]; j++) {
//       r1 = drand48();
//       if (r1 <= threshold) {
//         sampled_age = -log(1.0 - r1 * (eigenvalue + death_rate) * partition_function) /
//                       (eigenvalue + death_rate);
//       } else {
//         sampled_age = -(log(partition_function * (1 - r1) * (1 + eigenvalue + death_rate)) - ag1s) /
//                       (1 + eigenvalue + death_rate);
//       }
  
//       sampled_age = fmin(sampled_age, MAX_AGE); // Evita edades absurdas
  
//       ((*pStochasticAges)[i]->age_distribution)[j] = sampled_age;
//     }
  
//     // Escribir la distribución de edad en un archivo
//     fprintf(ageDistFile, "Slot %ld Age Distribution:\n", i);
//     for (j = 0; j < (*pncells_per_slot)[i]; j++) {
//       fprintf(ageDistFile, "%lf ", ((*pStochasticAges)[i]->age_distribution)[j]);
//     }
//     fprintf(ageDistFile, "\n\n");
  
//     printf("Slot %ld procesado. Máxima edad generada: %lf\n", i, sampled_age);
//   }
  
//   fclose(INITIAL_POPULATION);
//   fclose(ageDistFile);
  
//   return n_spatial_slots;
//   }
  

long Read_Init_Space_Oxygen(
                     FILE *DATA_FILE,
                     double **pinitial_oxygen
                     ){
    
    int c;
    long i, nlines=0;
    
    //Compute number of spatial slots
    while((c=getc(DATA_FILE))!=EOF){if(c=='\n'){nlines++;};};
    nlines++; //We do not jump from last line
    rewind(DATA_FILE);
    
    //book dynamic vectors
    if((*pinitial_oxygen=(double *) malloc(nlines*sizeof(double)))==NULL){
      fprintf(stderr,"Error, memory could not be assigned \n");
        exit(1);
    };
   
    
    //Read the info
    //store initial_oxygen in oxygen_level
    for(i=0;i<nlines;i++){
        // fscanf(DATA_FILE,"%lf",*pinitial_oxygen+i);
         if (fscanf(DATA_FILE, "%lf ", *pinitial_oxygen + i) != 1) {
    fprintf(stderr, "Warning: failed to read oxgen value at index %ld\n", i);
}
    };
    
    fclose(DATA_FILE);
    
    return(nlines);
    
}; //End Read_Init_Space_Oxygen





void Read_params_population(struct population_params *pop,
                            FILE *file
                            ){

//   struct sim_parameters *p;

//   p= (struct sim_parameters *) params;

//     fscanf(PARAMETERS,"%lf %lf %lf %lf %lf %lf",
//        &(p->death_rate_hat),&(p->tau_p),&(p->aplus),&(p->p6_over_p3),
//           &(p->diff_coef_pop),&(p->survival_rate));
//     // fclose(PARAMETERS);


//         printf(" inside read fs is %lf \n", p->survival_rate); 
//         printf(" inside read death rate is %lf \n",p->death_rate_hat); 

//         fclose(file); 

char line[256], key[128];
    double value;

    while (fgets(line, sizeof(line), file))
    {
        if (line[0] == '#' || strlen(line) < 3)
            continue;

        if (sscanf(line, "%127[^=]=%lf", key, &value) == 2)
        {
            for (char *p = key; *p; p++)
                if (*p == ' ' || *p == '\t')
                    *p = '\0';

            if (strcmp(key, "diffusion") == 0) pop->diff_coef = value;
            else if (strcmp(key, "death_rate") == 0) pop->death_rate = value;
            else if (strcmp(key, "a_minus") == 0) pop->a_minus = value;
            else if (strcmp(key, "tau_p") == 0) pop->tau_p = value;
        }
    }

    fclose(file);
}; //End Read_params_population



void Read_params_sim(struct sim_parameters *sim,
                     FILE *file,
                     double *ptstop,
                     long *pn_files,
                     double *pDelta_x,
                    double *pDelta_t
                     ){

//   struct sim_parameters *p;

//   p= (struct sim_parameters *) params;
    
//     fscanf(SIM_DATA,"%lf %lf %lf %lf %lf %ld %lf %lf",
//            &(p->k_decay_hat),&(p->k_consumption_hat),&(p->diff_coef_oxygen),
//            &(p->source_oxygen_hat),ptstop,pn_files,pDelta_x,pDelta_t);
//     // fclose(SIM_DATA);
//     printf(" read params sim \n"); 
char line[256], key[128];
    double value;

    while (fgets(line, sizeof(line), file))
    {
        // Ignorar comentarios o líneas vacías
        if (line[0] == '#' || strlen(line) < 3)
            continue;

        // Buscar formato clave = valor
        if (sscanf(line, "%127[^=]=%lf", key, &value) == 2)
        {
            // Quitar espacios y tabuladores del nombre de la clave
            for (char *p = key; *p; p++)
                if (*p == ' ' || *p == '\t')
                    *p = '\0';

            // --- Parámetros generales ---
            if (strcmp(key, "T_end") == 0) sim->tStop = value;
            else if (strcmp(key, "N_files") == 0) sim->n_files = (long)value;
            else if (strcmp(key, "delta_x") == 0) sim->delta_x = value;
            else if (strcmp(key, "delta_t") == 0) sim->delta_t = value;
            else if (strcmp(key, "n_xslots") == 0) sim->n_xslots = (long)value;

            // --- Parámetros del oxígeno ---
            else if (strcmp(key, "k_decay") == 0) sim->k_decay = value;
            else if (strcmp(key, "k_consumption") == 0) sim->k_consumption = value;
            else if (strcmp(key, "source_oxygen") == 0) sim->source_oxygen = value;
            else if (strcmp(key, "diff_coef_oxygen") == 0) sim->diff_coef_oxygen = value;
            else if (strcmp(key, "p6_over_p3") == 0) sim->p6_over_p3 = value;

            // --- Terapia ---
            else if (strcmp(key, "therapy_interval") == 0) sim->therapy_interval = value;
            else if (strcmp(key, "therapy_duration") == 0) sim->therapy_duration = value;
            else if (strcmp(key, "fs") == 0) sim->therapy_dose = value;
            else if (strcmp(key, "damaged_fraction") == 0) sim->damaged_fraction = value;
            else if (strcmp(key, "survival_rate") == 0) sim->survival_rate = value;

            // --- Otras opciones ---
            // else if (strcmp(key, "n_populations") == 0) sim->n_populations = (int)value;
        }
    }

    fclose(file);
    
}; //End Read_params_sim






