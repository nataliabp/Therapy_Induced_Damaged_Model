#include "Header.h"




void tridiag_neumann0(double alpha, double b, double gamma, long* n_cells, int size, gsl_vector *lower, gsl_vector *main, gsl_vector *upper) {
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

void create_diagonal_matrix(gsl_matrix* A, long* diagonal_values, int size) {
    gsl_matrix_set_zero(A); 

    for (int i = 0; i < size; ++i) {
        // Set the diagonal elements
        gsl_matrix_set(A, i, i, diagonal_values[i]);
        
        // Set off-diagonal elements to 0 (this is implicitly done)
       
    }
}

void CN_oxy(struct sim_parameters *params, double dt, double dx, long *n_cells, double *oxygen_concentration) {
    // printf("inside Crank nicolson oxygen solver\n"); 
    double k_consumption; 

    double k_decay;
    double source_oxygen; 
    double diff_coef; 
    double alpha; 
    double b; 
    double gamma; 
    // printf("oxygen inside crank nicolson before solving at first slot %lf\n", oxygen_concentration[0]); 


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
        // printf("gamma %e\n", gamma); 
        // printf("b %e\n", b); 
        // printf("alpha %e\n", alpha); 
 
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
    // printf("oxygen inside crank nicolson at first slot %lf\n", oxygen_concentration[0]); 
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




void GlobalPDE_Handler_Implicit(struct sim_parameters *sim,
    struct population_params *pop1, 
    struct population_params *pop2, 
                double tau,
                double *oxygen_concentration,
                long *number_of_cells, long counter
                ){

    double DeltaT; //refined time step
    double DeltaX; 
    double peak_number_of_cells;
    double stiff_consumption;
    long j=1;
    double TIME_INCREMENT=0.1;



    double k_consumption;
    long n_xslots;
    double CFL;



    TIME_INCREMENT=(sim->Delta_t_hat); //Time interval to advance in this call (dimensionless)
    //TIME_INCREMENT = tau; 
    k_consumption=(sim->k_consumption_hat); //recall that this is an effective rate constant (density conversion included)
    n_xslots=(sim->n_xslots);
    CFL=(sim->CFL_number);
    DeltaX = (sim->Delta_x_hat); 
    //printf("DElta x %e \n", DeltaX); 
    /////////////
    //Refine time step according to stability considerations
    peak_number_of_cells=GetMax_Long(number_of_cells,n_xslots);
    stiff_consumption=0.5/(1.0+k_consumption*peak_number_of_cells); 
    //we hope that during our time window "peak_number_of_cells" will not double, despite how fast it changes through
    
    DeltaT=min(TIME_INCREMENT,
                min(tau,
                    min(CFL,stiff_consumption)));
    DeltaT =(sim->Delta_t_hat);
    //////////////////////////////////
    //Perform temporal iteration
    //Create the sub-iteration structure (on each such step we perform Euler marching)

    // printf("tau t %e \n", tau); 
                    
    while(j*DeltaT<tau){
       

        CN_oxy(sim,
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
    // DeltaT= tau; 
    // DeltaT = 0.01; 
    // printf("inside oxygen pde solver"); 
    // printf("delta t %e \n", DeltaT);
    // printf("tau %lf \n", tau); 
    // printf("oxygen concentration at first slot %lf\n", oxygen_concentration[0]); 
    // printf("density of cells at first slot is %ld \n", number_of_cells[0]); 
    // DeltaT = tau; 
    //do the stuff again for this special time step
    
      CN_oxy(sim,
                   DeltaT,DeltaX,
                   number_of_cells,
                   oxygen_concentration
                   );

	// j = j_local; 
    
    counter = j; 
    // printf("counter si %ld \n", counter); 
}; //end GlobalPDE_Handler
