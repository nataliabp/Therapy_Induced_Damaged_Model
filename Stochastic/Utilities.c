

#include "Header.h"



//SUBROUTINES



//Reverses a string
//This is an example in Kernigan-Ritchie's book
void reverse(char s[]){
    
    int c,i,j;
    
    for(i=0,j=strlen(s)-1;i<j;i++,j--){
        c=s[i];
        s[i]=s[j];
        s[j]=c;
    };
}; //end reverse



//Converts an integer n into a string of characters s
//This is an example in Kernigan-Ritchie's book
void itoa(int n,
          char s[]
          ){
    
    int i, sign;
    
    if((sign=n)<0){n=-n;};
    i=0;
    
    do{
        s[i++]=n%10+'0';
    } while ((n/=10)>0);
    
    if(sign<0){s[i++]='-';};
    s[i]='\0';
    reverse(s);

}; //end itoa


//To use the quicksort in stdlib
int cmpfunc (const void * a, const void * b) 
{ 
    return ( *(double*)b - *(double*)a); //to sort from ascending to descending
};


//Data output handling
void Print_Vector_Double(
                FILE *OUTPUT_DATA, //where to print the stuff
                char *output_path, //where is that file located
                int iteration,  //current iteration of the method
                long vector_size, 
                double *vector
                ){

        
    char extension[5]=".txt";
    char tag[7]="";
    long slot;
    

    itoa(iteration,tag);
    strcat(output_path,tag);
    strcat(output_path,extension);
    
    if((OUTPUT_DATA=fopen(output_path,"w"))==NULL){
        fprintf(stderr,"Error: output file could not be opened\n");
        exit(1);
    };
    //print the stuff:
    for(slot=0;slot<vector_size-1;slot++){
        fprintf(OUTPUT_DATA,"%.10lf\n",vector[slot]);
    };
    fprintf(OUTPUT_DATA,"%.10lf",vector[slot]);
    
    //close the file
    fclose(OUTPUT_DATA);
    
}; //end Print_Vector


void Print_Vector_Long(
                FILE *OUTPUT_DATA, //where to print the stuff
                char *output_path, //where is that file located
                int iteration,  //current iteration of the method
                long vector_size, 
                long *vector
                ){

        
    char extension[5]=".txt";
    char tag[7]="";
    long slot;
    

    itoa(iteration,tag);
    strcat(output_path,tag);
    strcat(output_path,extension);
    
    if((OUTPUT_DATA=fopen(output_path,"w"))==NULL){
        fprintf(stderr,"Error: output file could not be opened\n");
        exit(1);
    };
    //print the stuff:
    for(slot=0;slot<vector_size-1;slot++){
        fprintf(OUTPUT_DATA,"%ld\n",vector[slot]);
    };
    fprintf(OUTPUT_DATA,"%ld",vector[slot]);
    
    //close the file
    fclose(OUTPUT_DATA);
    
}; //end Print_Vector



//Same as before but oncluding abcissae
void Print_VectorLocation(
                FILE *OUTPUT_DATA, //where to print the stuff
                char *output_path, //where is that file located
                char iteration,  //current iteration of the method
                long vector_size, 
                double *vector
                ){

        
    char extension[5]=".txt";
    char tag[7]="";
    long slot;
    

    itoa(iteration,tag);
    strcat(output_path,tag);
    strcat(output_path,extension);
    
    if((OUTPUT_DATA=fopen(output_path,"w"))==NULL){
        fprintf(stderr,"Error: output file could not be opened\n");
        exit(1);
    };
    //print the stuff:
    for(slot=0;slot<vector_size;slot++){
        fprintf(OUTPUT_DATA,"%ld %lf\n",slot,vector[slot]);
    };
    //close the file
    fclose(OUTPUT_DATA);
    
}; //end Print_VectorLocation





//Computing the coarse-grained proliferation rate lambda
//Including a survival rate (see eq. 48 de la Cruez et al 2016)
//We removed tau_p since we perform with adimensional units (see implementation notes)
double Get_Eigenvalue(
                    double threshold,  
                    double death_rate,
                    //double tau_p,//deprecated
                    double survival_rate
                    ){
    
    double aux=0.0;
    double eigenvalue=0.0;
    int i=0;
    

    //Newton's procedure
    
    if(threshold>=INFINITE_TIME){eigenvalue=-death_rate;}
    else{
        do{
            eigenvalue=aux;

            aux=eigenvalue
               -(eigenvalue + death_rate+1)
                 *(threshold*(eigenvalue + death_rate)
                    +log(1+eigenvalue + death_rate)-log(2*survival_rate)
                    )
                /(1 + threshold*(eigenvalue + death_rate+1));

            i++;
        }while((fabs(aux-eigenvalue)>TOL)&&(i<7));
        eigenvalue=aux;
        
    };//end if-else

    return(eigenvalue);
    
}; //end Get_Eigenvalue


//Specific routine to get the highest value in a given array
//Useful for those cases in which we do not loop through age structure
double GetMax(double *number_of_cells,long n_xslot){
    
    double temp_store=0;
    long x_slot;
    
    for(x_slot=0;x_slot<n_xslot;x_slot++){
        if(number_of_cells[x_slot]>temp_store){
            temp_store=number_of_cells[x_slot];
        };
    };
    
    return(temp_store);
    
}; //end GetMax


double GetMax_Long(long *number_of_cells,long n_xslot){
    
    double temp_store=0;
    long x_slot;
    
    for(x_slot=0;x_slot<n_xslot;x_slot++){
        if(number_of_cells[x_slot]>temp_store){
            temp_store=number_of_cells[x_slot];
        };
    };
    
    return(temp_store);
    
}; //end GetMax_Long



//Stuff to compute division thresholds depending on the spatial location
void Compute_division_threshold(
            struct sim_parameters *sim,
            struct population_params *pop, 
            double *division_threshold,     // encoding that info vs spatial location
            double *oxygen_concentration,   //current oxygen concentration vs space
            long right_boundary  //rightmost slot entering the computation (aka nslots here)
){
    
    long x_slot;
    double p6_over_p3;
    double c_crit;
    double aminus_hat;

    
    p6_over_p3=(sim->p6_over_p3);
    c_crit=(sim->critical_oxy_hat);
    aminus_hat=(pop->a_minus_hat);
    
    if(p6_over_p3>r_cr){
        for(x_slot=0;x_slot<=right_boundary;x_slot++){
            fprintf(stderr, "Vuelva usted manana\n");
        };
    }//end if p6/p3 above threshold
    else{
        for(x_slot=0;x_slot<=right_boundary;x_slot++){
            if(oxygen_concentration[x_slot]<=c_crit){division_threshold[x_slot]=INFINITE_TIME;}
            else{
                // printf("aminus %lf, oxygen %lf, c critic %lf\n", aminus_hat, oxygen_concentration[x_slot], c_crit);
                division_threshold[x_slot]=aminus_hat*pow(oxygen_concentration[x_slot]/c_crit-1,-beta_oxy);
            };
        }; 
    }; 
    
};// end Compute_division_threshold

//NOTES: 1) as it stands, cells do not freeze when they enter quiescence (CONFIRMADO CON TOMAS)
//2) TO BE updated in order to handle survival fractions-> CREO QUE AQUI survival fraction NO AFECTA


//NO FUNCIONA BIEN
void Check_for_extra_memory(struct age_structure **StochasticAges,
                            long n_xslots
                            ){

    long i;
    for (i = 0; i < n_xslots; i++){

        if((StochasticAges[i]->size_allocated_memory)
                -(StochasticAges[i]->ncells) <=2//MEMORY_GAP*0.5
            ){
            printf("Falta memoria: %ld %ld %ld \n",i,(StochasticAges[i]->size_allocated_memory),(StochasticAges[i]->ncells));
            //allocate more memory
            if(
                (
                    (StochasticAges[i]->age_distribution)= (double *) 
                        realloc((StochasticAges[i]->age_distribution),
                                sizeof(double)*((StochasticAges[i]->size_allocated_memory)+MEMORY_BATCH)
                                )
                )==NULL
            ){
                fprintf(stderr,"Error, memory could not be assigned \n");
                exit(1);
            };
            (StochasticAges[i]->size_allocated_memory)+=MEMORY_BATCH; //BUG que creaba segmentation fault (en Febrero 2023)
                                            //El no añadir esta linea
        };//end outer if
    };//end for

};//end check for eztra memory


// void Compute_equilibria(struct sim_parameters *params,
//                         double *pneq,
//                         double *pceq
//                         ){
//         struct sim_parameters *p;
//         double k_decay;
//         double k_consumption;
//         double source_oxygen;
//         double survival_rate;
//         double death_rate; //death rates 
//         double tau_p;
//         double p6_over_p3;
//         double ccritico;

//         p= (struct sim_parameters *) params;
//         k_decay=(p->k_decay_hat);
//         k_consumption=(p->k_consumption_hat);
//         source_oxygen=(p->source_oxygen_hat);
//         survival_rate=(p->survival_rate);
//         death_rate=(p->death_rate_hat);
//         tau_p=(p->tau_p);
//         p6_over_p3=(p->p6_over_p3);

//         ccritico=(typical_oxy*severe_hypoxia)*(c_cr(p6_over_p3)/c_cr(1));

//         *pceq=ccritico*(1+pow(
//                         log(2*survival_rate/(1+death_rate*tau_p))/(death_rate*aminus),
//                         -1/beta_oxy));
//         printf(" c critic is %lf \n", ccritico); 

//         printf(" oxygen equilibria is %lf \n", *pceq); 
//         printf(" aminusis %d \n", aminus); 
//         printf(" fs is %lf \n", survival_rate); 
//         printf(" death rate is %lf \n",death_rate); 


//         *pneq=(source_oxygen-k_decay*(*pceq))/(k_consumption*(*pceq));
//         printf(" pop equilibria is %lf \n", *pneq); 

//         *pceq=1.0; 
//         *pneq=1.0; 
// };//end compute equilibria     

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
    printf("n_equilibria inside compute_equilibria: %lf\n", pneq);
}

int Is_in_therapy(double t, gsl_matrix *therapy_intervals) {
    size_t n = therapy_intervals->size1;
    int therapy; 
    for (size_t i = 0; i < n; i++) {
        // printf("the current time is %lf \n", t); 

        double start = gsl_matrix_get(therapy_intervals, i, 0);
        double end = gsl_matrix_get(therapy_intervals, i, 1);
        // printf("the start is %lf \n", start); 
        // printf("the end is %lf \n", end); 


        if (t >= start && t <= end) {
            therapy = 1;
            break; 
        }
        else{
            therapy = 0; 
        }
    }

    return therapy;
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

           
void Rescale_parameters(struct sim_parameters *sim, struct population_params *pop, double ccr)
{
    pop->death_rate_hat = pop->death_rate * pop->tau_p;
    // p->aminus_hat = p->a_minus/ p->tau_p;
    pop->a_minus_hat = pop->a_minus / pop->tau_p;
    printf("rescale parameters \n"); 
    printf("dif coef oxy %.15lf\n", sim->diff_coef_oxygen); 
    printf("dif coef pop %.15lf\n", pop->diff_coef); 

    sim->diff_coefs_ratio = sim->diff_coef_oxygen / pop->diff_coef; //PROBLEMA CUANDO LA DIFUSION DE LAS DAÑADAS ES CERO. 

    sim->k_decay_hat = sim->k_decay * pop->tau_p;
    sim->k_consumption_hat = sim->k_consumption * pop->tau_p * pop->n_eq;
    sim->source_oxygen_hat = sim->source_oxygen * pop->tau_p / sim->c_eq;
    sim->typical_lengthscale = sqrt(pop->diff_coef * pop->tau_p);

    sim->critical_oxy_hat = ccr / sim->c_eq;

    sim->Delta_x_hat = sim->delta_x / sim->typical_lengthscale;
    sim->Delta_t_hat = sim->delta_t / pop->tau_p;

    pop->diff_coef_eff = 1.0 / (sim->Delta_x_hat * sim->Delta_x_hat);
    printf("delta_x hat %lf\n", sim->Delta_t_hat); 

    sim->diff_coefs_ratio = sim->diff_coefs_ratio / (sim->Delta_x_hat * sim->Delta_x_hat);

    // CFL condition
    sim->CFL_number = fmin(1.0 / (6 * sim->diff_coefs_ratio),
                           fmin(1.0 / (6 * pop->diff_coef_eff),
                                fmin(1.0 / (1.0 + sim->k_decay_hat), 1.0 / (1.0 + pop->death_rate_hat))));
}

gsl_matrix *Therapy_Intervals(double t_total, double t_therapy, double t_interval)
{
    // Calcular cuántos ciclos caben en el tiempo total
    int n_ciclos = (int)(t_total / t_interval) + 1;

    // Crear matriz n_ciclos x 2
    gsl_matrix *intervalos = gsl_matrix_alloc(n_ciclos, 2);

    double t_inicio = 0.0;
    int i = 0;

    while (t_inicio < t_total && i < n_ciclos)
    {
        double t_fin = t_inicio + t_therapy;

        if (t_fin > t_total)
            t_fin = t_total;

        gsl_matrix_set(intervalos, i, 0, t_inicio);
        gsl_matrix_set(intervalos, i, 1, t_fin);

        t_inicio += t_interval;
        i++;
    }

    // Si el último ciclo excedió el total, reducimos la matriz
    if (i < n_ciclos)
    {
        gsl_matrix *resized = gsl_matrix_alloc(i, 2);
        for (int j = 0; j < i; j++)
        {
            gsl_matrix_set(resized, j, 0, gsl_matrix_get(intervalos, j, 0));
            gsl_matrix_set(resized, j, 1, gsl_matrix_get(intervalos, j, 1));
        }
        gsl_matrix_free(intervalos);
        intervalos = resized;
    }

    return intervalos;
}
// void Output_Setup(char label1[200], char usertag[100], char label2[200], char label_damaged[200], char create_folder[300], char label_flux[200], char label_birthrate[200], char output_path1[200], char output_path2[200], char output_path_damaged[200], char output_path_birthrate[200], char output_path_flux[200])
// {
//     strcat(label1, usertag);
//     strcat(label2, usertag);
//     strcat(label_damaged, usertag);

//     strcat(create_folder, label1);
//     system(create_folder);

//     strcpy(create_folder, "mkdir ");
//     strcat(create_folder, label2);
//     system(create_folder);

//     strcpy(create_folder, "mkdir ");
//     strcat(create_folder, label_damaged);
//     system(create_folder);

//     strcpy(create_folder, "mkdir ");
//     strcat(create_folder, label_flux);
//     system(create_folder);

//     strcpy(create_folder, "mkdir ");
//     strcat(create_folder, label_birthrate);
//     system(create_folder);
//     strcat(label1, "/Out");
//     strcpy(output_path1, label1);

//     strcat(label2, "/Out");
//     strcpy(output_path2, label2);

//     strcat(label_damaged, "/Out");
//     strcpy(output_path_damaged, label_damaged);

//     strcat(label_birthrate, "/Out");
//     strcpy(output_path_birthrate, label_birthrate);

//     strcat(label_flux, "/Out");
//     strcpy(output_path_flux, label_flux);
// }
void Output_Setup(
    char label1[200], char usertag[100],
    char label2[200], char label_damaged[200],
    char create_folder[300], char label_flux[200],
    char label_birthrate[200],
    char output_path1[200], char output_path2[200],
    char output_path_damaged[200], char output_path_birthrate[200],
    char output_path_flux[200]
)
{
    strcat(label1, usertag);
    strcat(label2, usertag);
    strcat(label_damaged, usertag);

    strcat(create_folder, label1);
    int ret1 = system(create_folder);
    if (ret1 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }

    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label2);
     int ret2 = system(create_folder);
    if (ret2 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }

    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label_damaged);
     int ret3 = system(create_folder);
    if (ret3 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }

    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label_flux);
     int ret4 = system(create_folder);
    if (ret4 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }
    strcpy(create_folder, "mkdir ");
    strcat(create_folder, label_birthrate);
     int ret5 = system(create_folder);
    if (ret5 != 0)
    {
        fprintf(stderr, "Warning: failed to create folder with command '%s'\n", create_folder);
    }

    strcat(label1, "/Out");
    strcpy(output_path1, label1);

    strcat(label2, "/Out");
    strcpy(output_path2, label2);

    strcat(label_damaged, "/Out");
    strcpy(output_path_damaged, label_damaged);

    strcat(label_birthrate, "/Out");
    strcpy(output_path_birthrate, label_birthrate);

    strcat(label_flux, "/Out");
    strcpy(output_path_flux, label_flux);
}
