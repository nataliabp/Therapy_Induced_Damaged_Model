#include "Header.h"




void tridiag_neumann0(double alpha, double b, double gamma, double* n_cells, int size, gsl_vector *lower, gsl_vector *main, gsl_vector *upper) {
    // Fill main diagonal with 1 + 2 * alpha - gamma - b * n_cells
    double main_value = 1 + 2 * alpha - gamma;
    for (int i = 0; i < size; ++i) {
        gsl_vector_set(main, i, main_value - b * n_cells[i]);
    }

    // Fill lower diagonal: -alpha except the last element (-2 * alpha)
    for (int i = 0; i < size - 1; ++i) {
        gsl_vector_set(lower, i, (i == size - 2) ? -2 * alpha : -alpha);
    }

    // Fill upper diagonal: -alpha, except the first element (-2 * alpha)
    gsl_vector_set(upper, 0, -2 * alpha);
    for (int i = 1; i < size - 1; ++i) {
        gsl_vector_set(upper, i, -alpha);
    }
}


// Function to construct the modified Crank-Nicolson matrix structure with Neumann BC =0
void cn_neumann0(gsl_matrix* A, int size) {
    for (int i = 0; i < size; ++i) {
        // First row (index 0) and last row (index size-1)
        if (i == 0) {
            gsl_matrix_set(A, i, i, -2);  // First diagonal
            if (i < size - 1) {
                gsl_matrix_set(A, i, i + 1, 2);  // First super-diagonal
            }
        } else if (i == size - 1) {
            gsl_matrix_set(A, i, i - 1, 2);  // Last sub-diagonal
            gsl_matrix_set(A, i, i, -2);  // Last diagonal
        } else {
            // For intermediate rows, set the structure: -2, 1, -2, 1
            gsl_matrix_set(A, i, i - 1, 1);  // Sub-diagonal
            gsl_matrix_set(A, i, i, -2);  // Main diagonal
            gsl_matrix_set(A, i, i + 1, 1);  // Super-diagonal
        }
    }
}


// void create_diagonal_matrix(gsl_matrix* A, long* diagonal_values, int size) {
//     for (int i = 0; i < size; ++i) {
//         // Set the diagonal elements
//         gsl_matrix_set(A, i, i, diagonal_values[i]);
        
//         // Set off-diagonal elements to 0 (this is implicitly done)
//         for (int j = 0; j < size; ++j) {
//             if (i != j) {
//                 gsl_matrix_set(A, i, j, 0.0);
                
//             }
//         }
//     }
// }

void create_diagonal_matrix(gsl_matrix* A, double *diagonal_values, int size) {
    gsl_matrix_set_zero(A); 

    for (int i = 0; i < size; ++i) {
        // Set the diagonal elements
        gsl_matrix_set(A, i, i, diagonal_values[i]);
        
        // Set off-diagonal elements to 0 (this is implicitly done)
       
    }
}

void EvalPop_CN(struct sim_parameters *params, double dt,
                    double *density_of_individuals,
                    double *division_threshold,  double *lambda,
                    double alpha, double b, double gamma, int *detSlots, int **deterministic_slots
                    ){
    
    
    long x_slot; 
    int n_xslots;
    double death_rate;
    double tau_p;
    double survival_rate;
    struct sim_parameters *p;
    p= (struct sim_parameters *) params;
    int n_detSlots = *detSlots; 
    // n_xslots=(p->n_xslots);
   
    death_rate=(p->death_rate_hat);
    tau_p=(p->tau_p);
    survival_rate=(p->survival_rate);
   
   //Note that the eigenvalue depends on space actually
   // Compute the eigenvalue for each spatial slot. This array will be in the diagonal matrix
    for(x_slot=0;x_slot<n_detSlots;x_slot++){
            
            lambda[x_slot]=Get_Eigenvalue(division_threshold,
                            (*deterministic_slots)[x_slot],
                            death_rate,
                            tau_p,
                            survival_rate); };
                            
    lambda[n_detSlots-1] = 0; // Reactions wont happen in a deterministically way, only diffusion

    //   for (size_t i = 0; i < n_xslots; ++i) {
    //     fprintf(stdout,"oxygen at position %ld is %e", i, oxygen_concentration[i]); 

    // }
    // Allocate memory for matrices and vectors
    gsl_matrix* A = gsl_matrix_calloc(n_detSlots, n_detSlots);
    gsl_matrix* I = gsl_matrix_calloc(n_detSlots, n_detSlots);
    
     // Check if memory allocation was successful
    if (!A || !I) {
        fprintf(stderr, "Memory allocation failed for A and I!\n");
        exit(1); // Exit if memory allocation fails
    }
    
    cn_neumann0(A,n_detSlots); 
    gsl_matrix_set_identity(I); 

    // gsl_matrix* D = gsl_matrix_calloc(n_xslots, n_xslots); 
    // gsl_matrix* rhs = gsl_matrix_calloc(n_xslots, n_xslots);
    // gsl_vector* S = gsl_vector_calloc(n_xslots); 
    // gsl_vector* cj = gsl_vector_calloc(n_xslots);
    // gsl_vector* lower = gsl_vector_calloc(n_xslots - 1);
    // gsl_vector* main = gsl_vector_calloc(n_xslots);
    // gsl_vector* upper = gsl_vector_calloc(n_xslots - 1);
    // gsl_vector* c_new = gsl_vector_calloc(n_xslots);
    gsl_matrix* D = gsl_matrix_calloc(n_detSlots, n_detSlots); 
    gsl_matrix* rhs = gsl_matrix_calloc(n_detSlots, n_detSlots);
    gsl_vector* S = gsl_vector_calloc(n_detSlots); 
    gsl_vector* cj = gsl_vector_calloc(n_detSlots);
    gsl_vector* lower = gsl_vector_calloc(n_detSlots - 1);
    gsl_vector* main = gsl_vector_calloc(n_detSlots);
    gsl_vector* upper = gsl_vector_calloc(n_detSlots - 1);
    gsl_vector* c_new = gsl_vector_calloc(n_detSlots);

    // Check if memory allocation was successful
    if ( !D || !rhs || !S || !cj || !lower || !main || !upper || !c_new) {
        fprintf(stderr, "Memory allocation failed!\n");
        exit(1); // Exit if memory allocation fails
    }

   gsl_matrix_scale(A, alpha); 
    

    // Constructing (1+gamma)Id = I1
    
    gsl_matrix_scale(I, 1 + gamma);
 
    // Construct diagonal matrix D
    create_diagonal_matrix(D, lambda, n_detSlots);
    gsl_matrix_scale(D, b);

    // Set source term vector S
    gsl_vector_set_all(S,0);

    // Sum of all terms for rhs: [(1+gamma)I + alpha A + diag(nj) beta] * c_j
    gsl_matrix_memcpy(rhs, A);
    gsl_matrix_add(rhs, I);
    gsl_matrix_add(rhs, D);

    // Copy oxygen_concentration to cj vector
    for (int i = 0; i < n_detSlots; ++i) {
        gsl_vector_set(cj, i, density_of_individuals[(*deterministic_slots)[i]]);
    }

    // Multiply the terms and store in S
    gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj,1.0, S);
   //gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);
     
    //printf("dt %e \n", dt);
    // // Fill the tridiagonal matrix components for the LHS
    tridiag_neumann0(alpha, b, gamma, lambda, n_detSlots, lower, main, upper);

    // Solve the system using tridiagonal solver
    gsl_linalg_solve_tridiag(main, upper, lower, S, c_new);
 
    for (size_t i = 0; i < n_detSlots; ++i) {
        density_of_individuals[(*deterministic_slots)[i]] = gsl_vector_get(c_new, i);
        // fprintf(stdout,"oxygen at position %ld is %e", i, oxygen_concentration[i]); 

    }
   
 
    gsl_matrix_free(D);
    gsl_matrix_free(rhs);
    gsl_vector_free(S);
    gsl_vector_free(cj);
    gsl_vector_free(lower);
    gsl_vector_free(main);
    gsl_vector_free(upper);
    gsl_vector_free(c_new);
    gsl_matrix_free(A);
    gsl_matrix_free(I);
    
}; //end EvalPopulation(_targeted)
void CN_oxy(struct sim_parameters *params, double dt, double dx, double *n_cells, double *oxygen_concentration) {
  
    double k_consumption; 

    double k_decay;
    double source_oxygen; 
    double diff_coef; 
    double alpha; 
    double b; 
    double gamma; 


    struct sim_parameters *p;
    int n_xslots;
    p= (struct sim_parameters *) params;
    n_xslots=(p->n_xslots);
    k_consumption = (p->k_consumption_hat); // Correctly use the params pointer
    n_xslots = (p->n_xslots);
    k_decay = (p->k_decay_hat);
    diff_coef = (p->diff_coefs_ratio);
    source_oxygen = (p->source_oxygen_hat);
    alpha = (diff_coef * dt) / 2;
    //alpha = 0; 
    b = -(k_consumption * dt / 2); 

    gamma = -(k_decay * dt / 2);
        // printf("gamma %e", gamma); 
 
    // Define matrices for crank nicolson 
    gsl_matrix* D = gsl_matrix_calloc(n_xslots, n_xslots); 
    gsl_matrix* rhs = gsl_matrix_calloc(n_xslots, n_xslots);
    gsl_vector* S = gsl_vector_calloc(n_xslots); 
    gsl_vector* cj = gsl_vector_calloc(n_xslots);
    gsl_vector* lower = gsl_vector_calloc(n_xslots - 1);
    gsl_vector* main = gsl_vector_calloc(n_xslots);
    gsl_vector* upper = gsl_vector_calloc(n_xslots - 1);
    gsl_vector* c_new = gsl_vector_calloc(n_xslots);
    gsl_matrix* A= gsl_matrix_calloc(n_xslots, n_xslots); 
    gsl_matrix* I = gsl_matrix_calloc(n_xslots, n_xslots);
    

     // Check if memory allocation was successful
    if ( !A || !I || !D || !rhs || !S || !cj || !lower || !main || !upper || !c_new) {
        fprintf(stderr, "Memory allocation failed for CN matrices when evaluating oxygen!\n");
        exit(1); // Exit if memory allocation fails
    }
    gsl_matrix_set_zero(A); 
    cn_neumann0(A,n_xslots); 
    gsl_matrix_set_identity(I); 
    gsl_matrix_scale(A, alpha); 
    gsl_matrix_scale(I, 1 + gamma);

    // Construct diagonal matrix D
    create_diagonal_matrix(D, n_cells, n_xslots);
    gsl_matrix_scale(D, b);
    

    // Set source term vector S
    gsl_vector_set_all(S,source_oxygen*dt);
   // ∂c/∂t = Dc ∂^2c/∂x^2 - k1nc - k2c + S
    // Sum of all terms for rhs: [(1+gamma)I + alpha A + diag(nj) beta] * c_j
    gsl_matrix_memcpy(rhs, A);
    gsl_matrix_add(rhs, I);
    gsl_matrix_add(rhs, D);
    
    // Copy oxygen_concentration to cj vector
    for (int i = 0; i < n_xslots; ++i) {
        gsl_vector_set(cj, i, oxygen_concentration[i]);
    }
    
    // Multiply the terms and store in S
    gsl_blas_dgemv(CblasNoTrans, 1.0, rhs, cj, 1.0, S);

 
    // Fill the tridiagonal matrix components for the LHS
    tridiag_neumann0(alpha, b, gamma, n_cells, n_xslots, lower, main, upper);
   
    
    // Solve the system using tridiagonal solver
    gsl_linalg_solve_tridiag(main, upper, lower, S, c_new);
  
    // Copy the result back to oxygen_concentration
    for (size_t i = 0; i < n_xslots; ++i) {
        oxygen_concentration[i] = gsl_vector_get(c_new, i);
    }

    // Free the allocated memory
    gsl_matrix_free(D);
    gsl_matrix_free(A);
    gsl_matrix_free(I);
    gsl_matrix_free(rhs);
    gsl_vector_free(S);
    gsl_vector_free(cj);
    gsl_vector_free(lower);
    gsl_vector_free(main);
    gsl_vector_free(upper);
    gsl_vector_free(c_new);
}




void Oxygen_PDE_Handler_Implicit(struct sim_parameters *params,
                double tau,
                double *oxygen_concentration,
                double *number_of_cells, long counter
                ){

    double DeltaT; //refined time step
    double DeltaX; 
    double peak_number_of_cells;
    double stiff_consumption;
    long j=1;
    double TIME_INCREMENT=0.1;

    struct sim_parameters *p;

    double k_consumption;
    long n_xslots;
    double CFL;

    p= (struct sim_parameters *) params;

    TIME_INCREMENT=(p->Delta_t_hat); //Time interval to advance in this call (dimensionless)
    //TIME_INCREMENT = tau; 
    k_consumption=(p->k_consumption_hat); //recall that this is an effective rate constant (density conversion included)
    n_xslots=(p->n_xslots);
    CFL=(p->CFL_number);
    DeltaX = (p->Delta_x_hat); 
    //printf("DElta x %e \n", DeltaX); 
    /////////////
    //Refine time step according to stability considerations
    peak_number_of_cells=GetMax(number_of_cells,n_xslots);
    stiff_consumption=0.5/(1.0+k_consumption*peak_number_of_cells); 
    //we hope that during our time window "peak_number_of_cells" will not double, despite how fast it changes through
    
    DeltaT=min(TIME_INCREMENT,
                min(tau,
                    min(CFL,stiff_consumption)));
    DeltaT =(p->Delta_t_hat);
    //////////////////////////////////
    //Perform temporal iteration
    //Create the sub-iteration structure (on each such step we perform Euler marching)
    // printf("delta t %e \n", DeltaT); 
    // printf("tau t %e \n", tau); 

    while(j*DeltaT<tau){
       

        CN_oxy(p,
                   DeltaT,DeltaX,
                   number_of_cells,
                   oxygen_concentration
                   );
       // printf("oxy %e \n", oxygen_concentration[0]); 
        
        j++;
        
    };//end while intermediate time steps
    // printf("j %ld \n", j); 
    //last thrust until we meet tau exactly:
    DeltaT=tau-(j-1)*DeltaT;
    // DeltaT = 0.01; 
    //do the stuff again for this special time step
    
      CN_oxy(p,
                   DeltaT,DeltaX,
                   number_of_cells,
                   oxygen_concentration
                   );
	// j = j_local; 
    
}; //end GlobalPDE_Handler


void Population_PDE_Handler_Implicit(	
                struct sim_parameters *params,
                double tau, 
                double *density_of_individuals,
                double *division_threshold,
                double *oxygen_concentration, double *lambda, 
                int *n_detSlots, int **deterministic_slots
                ){
    
    double DeltaT; //refined time step
    double peak_density_of_cells;
    double stiff_consumption;
    double alpha_n; 
    double alpha_c; 
    double b_c; 
    double b_n; 
    double gamma_c; 
    double gamma_n; 
    double k_decay; 
    double Dc; 
    double Dn; 
    long j=1;
    double TIME_INCREMENT=1.0;
    DeltaT = tau; 
    struct sim_parameters *p;

    double k_consumption;
    long n_xslots;
    double CFL;
    double DeltaX; 
    p= (struct sim_parameters *) params;
  
    TIME_INCREMENT=(p->Delta_t_hat); //Time interval to advance in this call (dimensionless)
    TIME_INCREMENT = tau; 
    //TIME_INCREMENT = 0.01; 
    k_consumption=(p->k_consumption_hat);
    n_xslots=(p->n_xslots);
    CFL=(p->CFL_number);
    Dc = (p->diff_coefs_ratio); 
    Dn = (p->diff_coef_eff); 
    DeltaX = (p->Delta_x_hat); 
    k_decay = (p->k_decay_hat); 
    /////////////
    //Refine time step according to stability considerations
    peak_density_of_cells=GetMax(density_of_individuals,n_xslots);
    stiff_consumption=0.5/(1.0+k_consumption*peak_density_of_cells); 
    //we hope that during our time window "peak_number_of_cells" will not double, despite how fast it changes through
    
    //DeltaT=min(TIME_INCREMENT,min(CFL,stiff_consumption));
    // DeltaT = (p->Delta_t_hat); 

    alpha_n = (Dn* DeltaT) / 2; // we dont include the dx^2 in the denominator bc the adimensionalization
    alpha_c = (Dc * DeltaT) / 2; 
    b_n = DeltaT / 2; 

    b_c =-( k_consumption * DeltaT / 2); 
    gamma_n =0; 
    gamma_c =-( k_decay * DeltaT / 2); 
   
    //////////////////////////////////
    //Perform temporal iteration
    //Create the sub-iteration structure (on each such step we perform Euler marching)

    // while(j*DeltaT<TIME_INCREMENT){ 
    //     printf("j, delta t %ld, %e \n", j, DeltaT); 

        EvalPop_CN(p, tau, density_of_individuals, 
                        division_threshold,lambda, alpha_n, b_n, gamma_n, n_detSlots, deterministic_slots); 
        
        // EvalOxy_CN(p, DeltaT, density_of_individuals, 
        //                 oxygen_concentration, alpha_c, b_c, gamma_c); 

        // TODO: "COMPUTE DIVISION THRESHOLD DESPUES DE ACTUALIZAR PARTE ESTOCASTICA"
        // NABP 14/02: yo creo que esto deberia ir depsues de haber actualizado tb la parte estocastica !!!! 

        // Compute_division_threshold(p, division_threshold, oxygen_concentration, n_xslots-1); 
        
    //     j++;
        
    // };//end while intermediate time steps
    
    //last thrust until we meet TIME_INCREMENT =1 (internal uds) exactly:
    //DeltaT=TIME_INCREMENT-(j-1)*DeltaT;
    // DeltaT = (p->Delta_t_hat); 

    //     EvalPop_CN(p, DeltaT, density_of_individuals, 
    //                     division_threshold,lambda, alpha_n, b_n, gamma_n, n_detSlots, deterministic_slots); 
        
    //     // EvalOxy_CN(p, DeltaT, density_of_individuals, 
    //     //                 oxygen_concentration, alpha_c, b_c, gamma_c); 

    //     Compute_division_threshold(p, division_threshold, oxygen_concentration, n_xslots-1); 

    
}; //end GlobalPDE_Handler
