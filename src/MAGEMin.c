/*@ ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 **
 **   Project      : MAGEMin
 **   License      : GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007
 **   Developers   : Nicolas Riel, Boris Kaus
 **   Contributors : Moccetti, N. B., Dominguez, H., Assunção J., Green E., Dolejš, D., Berlie N., and Rummel L.
 **   Organization : Institute of Geosciences, Johannes-Gutenberg University, Mainz
 **   Contact      : nriel[at]uni-mainz.de, kaus[at]uni-mainz.de
 **
 ** ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ @*/

// Available thermodynamic dataset                       
// ================================
 
// Metapelite 			(White et al., 2014)
// Metabasite 			(Green et al., 2016)
// Igneous 	  			(Holland et al., 2018)
// Ultramafic 			(Evans & Frost, 2021)
// Ultramafic extended	(Evans & Frost, 2021 + Green et al., 2016)
// Mantle 	  			(Holland et al, 2013)
// Igneous alkaline dry (Weller et al, 2024)

// Imported libraries                       
// ==================

// - LAPACKE (C version of LAPACK)                         
// - NLopt  (https://nlopt.readthedocs.io/)                
// - uthash (https://troydhanson.github.io/uthash/)        
// - ketopt (https://github.com/attractivechaos/klib/blob/master/ketopt.h) 


#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <complex.h> 

#include "uthash.h"
#include "hash_init.h"
#include "ketopt.h"
#include "nlopt.h"  

#ifdef USE_MPI
	#include "mpi.h"
#endif

#include "toolkit.h"
#include "io_function.h"
#include "gem_function.h"

#include "simplex_levelling.h"
#include "initialize.h"
#include "ss_min_function.h"
#include "pp_min_function.h"
#include "dump_function.h"
#include "PGE_function.h"
#include "phase_update_function.h"
#include "all_solution_phases.h"
#include "MAGEMin.h"
#include "face_function.h"
#include "TC_database/NS_opt_function.h"

/** 
  Main routine
*/
int main(		int    argc, 
				char **argv
){
	int 	rank;
	
	#ifdef USE_MPI
		MPI_Init(&argc, &argv);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif

	/* call the main MAGEMin routine */
	runMAGEMin(argc, argv);
   
	#ifdef USE_MPI
		MPI_Finalize();
	#endif

	return 0;
}

/** 
  call MAGEMin
*/
int runMAGEMin(			int    argc, 
						char **argv
){
	int 	i,j,k;
	int 	rank, numprocs;

	double 	time_taken;

	/* Select the endmember database */
   	
	clock_t t = clock(),u = clock(); 

	/*
	  initialize MPI communicators 
	*/
	#ifdef USE_MPI
		MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
		MPI_Comm_rank(MPI_COMM_WORLD, &rank);
	#endif
	/*
		initiliaze structures
	*/
	global_variable gv;
	bulk_info 		z_b;	
	Databases 		DB;

	/*
	  allocate global variables 
	*/	
	gv = global_variable_alloc(		&z_b );
	

	/** 
		Read command-line arguments and set default parameters
	*/
	gv = ReadCommandLineOptions(	 gv,
									&z_b,
									 argc,
									 argv			);

	gv = SetupDatabase(				gv,
								   &z_b				);


	/*
	  initialize global structure to store shared variables (e.g. Gamma, SS and PP list, ...) 
	*/
	gv = global_variable_init( 		 gv,
									&z_b 			);

	/* 
	  Allocate both pure and solid-solution databases 
	*/
	DB = InitializeDatabases(		 gv,
									 gv.EM_database	);

	/*
	  initialize simplex (levelling stage using pseudocompounds) 
	*/
	simplex_data 					 splx_data;
	init_simplex_A(			   		&splx_data,
									 gv				);
	init_simplex_B_em(				&splx_data,
								 	 gv				);

	/*
	  initialize output	
	*/
	dump_init( gv );	

	/* 
	  get data from input file 
	*/
	io_data input_data[gv.n_points];
	if (strcmp( gv.File, "none") != 0){	
		read_in_data(gv, input_data, gv.n_points);			
	}

	/* 
	  get bulk rock composition parsed from args 
	*/
	gv = get_tests_bulks(  	 gv );
	
	/****************************************************************************************/
	/**                               LAUNCH MINIMIZATION ROUTINE                          **/
	/****************************************************************************************/
	#ifdef USE_MPI
		if (rank==0 && gv.verbose != -1){
			printf("\nRunning MAGEMin %5s on %d cores {\n", gv.version, numprocs);
			printf("═══════════════════════════════════════════════\n");
		}
	#else
		if (gv.verbose != -1){
			printf("\nRunning Serial MAGEMin %5s {\n", gv.version);
			printf("═══════════════════════════════════════════════\n");
		}
	#endif


	for (int point = 0; point < gv.n_points; point++){
		#ifdef USE_MPI
        	if ( (point % numprocs != rank)) continue;   	/** this ensures that, in parallel, not every point is computed by every processor (instead only every numprocs point). Only applied to Mode==0 */
		#endif
		t              = clock();										/** reset loop timer 				*/
		gv.numPoint    = point; 										/** the number of the current point */

		z_b = retrieve_bulk_PT(				gv,
											input_data,
											point,
											z_b							);

		/* reset global variables flags 											*/
		gv = reset_gv(						gv,
											z_b,
											DB.PP_ref_db,
											DB.SS_ref_db				);

		/** reset bulk rock information (needed for parallel point calculation) 	*/
		z_b = reset_z_b_bulk(				gv,				
											z_b							);	
	
		/** reset simplex memory 													*/
		reset_simplex_A(			   	   &splx_data,
											z_b,
											gv							);
											
		reset_simplex_B_em(				   &splx_data,
											gv							);
				
		/** reset considered phases structure 										*/
		reset_cp(							gv,												
											z_b,
											DB.cp						);	
											
		/** reset pure and solution phases											*/
		reset_SS(							gv,												
											z_b,
											DB.SS_ref_db				);	
		
		/** reset stable phases														*/
		reset_sp(							gv,
											DB.sp						);

		/* Perform calculation for a single point 									*/	
		gv = ComputeG0_point(				gv.EM_database, 
											z_b,											/** bulk rock informations 			*/
											gv,												/** global variables (e.g. Gamma) 	*/

											DB.PP_ref_db,									/** pure phase database 			*/
											DB.SS_ref_db				);

		gv = ComputeEquilibrium_Point(		gv.EM_database, 
											input_data[point],
											z_b,											/** bulk rock informations 			*/
											gv,												/** global variables (e.g. Gamma) 	*/
											
										   &splx_data,
											DB.PP_ref_db,									/** pure phase database 			*/
											DB.SS_ref_db,									/** solid solution database 		*/
											DB.cp						);

		gv = ComputePostProcessing(			z_b,											/** bulk rock informations 			*/
											gv,												/** global variables (e.g. Gamma) 	*/
											DB.PP_ref_db,									/** pure phase database 			*/
											DB.SS_ref_db,									/** solid solution database 		*/
											DB.cp						);

		/* Fill structure holding stable phase equilibrium informations 			*/
		fill_output_struct(					gv,												/** global variables (e.g. Gamma) 	*/
										   &splx_data,
											z_b,											/** bulk-rock informations 			*/

											DB.PP_ref_db,									/** pure phase database 			*/
											DB.SS_ref_db,									/** solution phase database 		*/
											DB.cp,
											DB.sp						);

		t 			= clock() - t; 
		time_taken 	= ((double)t)/CLOCKS_PER_SEC;
		gv.tot_time = time_taken*1000.0;

		/* Dump final results to files 												*/
		save_results_function(				gv,												/** global variables (e.g. Gamma) 	*/
											z_b,											/** bulk-rock informations 			*/
											DB.PP_ref_db,									/** pure phase database 			*/
											DB.SS_ref_db,									/** solution phase database 		*/
											DB.cp,
											DB.sp						);

		/* Print output to screen 													*/									/* in seconds 	 					*/
		#ifdef USE_MPI
			PrintOutput(gv, rank, point, DB, time_taken, z_b);									/* print output on screen 			*/
		#else
			PrintOutput(gv, 0, point, DB, time_taken, z_b);									/* print output on screen 			*/
		#endif
	}
	/* end of loop over points */

	/* wait for all cores to be finished */
	#ifdef USE_MPI
		MPI_Barrier(MPI_COMM_WORLD);		
	#endif

	/* now merge the parallel output files into one*/
	mergeParallelFiles(gv);

	if (gv.output_matlab >= 1){
		mergeParallel_matlab(gv);
	}
	/* free memory allocated to the input file data, if one was provided (must run
	   before FreeDatabases, which frees gv.File itself) */
	if (strcmp( gv.File, "none") != 0){
		free_input_data(input_data, gv.n_points);
	}

	/* free memory allocated to solution and pure phases, and to the simplex levelling structures */
	FreeDatabases(gv, DB, z_b, &splx_data);

	/* print the time */
	u = clock() - u; 
	
	if (gv.verbose != -1){
		time_taken = ((double)u)/(CLOCKS_PER_SEC); 				/** in seconds */
		#ifdef USE_MPI
			if (rank==0){
				printf("___________________________________\n");
				printf("MAGEMin comp time: %+3f ms }\n", time_taken*1000.0);
			}
		#else
			printf("___________________________________\n");
			printf("MAGEMin comp time: %+3f ms }\n", time_taken*1000.0);
		#endif

	}
    return 0;
}

/** 
  Compute stable equilibrium at given P/T/C point
*/
	global_variable ComputePostProcessing(			bulk_info 	 		 z_b,
													global_variable 	 gv,
													PP_ref  			*PP_ref_db,
													SS_ref  			*SS_ref_db,
													csd_phase_set  		*cp					){
	

	gv = compute_phase_mol_fraction(	gv,
										z_b,
										PP_ref_db,
										SS_ref_db,
										cp				);

	gv = remove_zero_amount_phases(		gv,
										z_b,
										PP_ref_db,
										SS_ref_db,
										cp				);

	gv = compute_activities (			gv.EM_database,	
										gv,
										PP_ref_db,
										z_b				);

	gv = compute_density_volume_modulus(gv.EM_database,
										z_b,										/** bulk rock informations 			*/
										gv,											/** global variables (e.g. Gamma) 	*/
										PP_ref_db,									/** pure phase database 			*/
										SS_ref_db,									/** solid solution database 		*/
										cp			);


	return gv;
}

/** 
  Compute the Gibbs energy of reference for PT conditions, for pure phases and solution phases
*/
	global_variable ComputeG0_point( 	int 				 EM_database,
										bulk_info 	 		 z_b,
										global_variable 	 gv,
										PP_ref  			*PP_ref_db,
										SS_ref  			*SS_ref_db				){

	/* initialize endmember database for given P-T point */
	if ( strcmp(gv.research_group, "tc") 	== 0 ){
		gv = init_em_db(		EM_database,
								z_b,											/** bulk rock informations 			*/
								gv,												/** global variables (e.g. Gamma) 	*/
								PP_ref_db						);

		/* Calculate solution phase data at given P-T conditions (G0 based on G0 of endmembers) */
		gv = init_ss_db(		EM_database,
								z_b,
								gv,
								SS_ref_db						);
	}
	else if ( strcmp(gv.research_group, "sb") 	== 0 ){
		gv = init_em_db_sb(		EM_database,
								z_b,											/** bulk rock informations 			*/
								gv,												/** global variables (e.g. Gamma) 	*/
								PP_ref_db						);

		/* Calculate solution phase data at given P-T conditions (G0 based on G0 of endmembers) */
		gv = init_ss_db_sb(		EM_database,
								z_b,
								gv,
								SS_ref_db						);
	}
	else if ( strcmp(gv.research_group, "gh") 	== 0 ){
		gv = init_em_db_gh(		EM_database,
								z_b,											/** bulk rock informations 			*/
								gv,												/** global variables (e.g. Gamma) 	*/
								PP_ref_db						);

		/* Calculate solution phase data at given P-T conditions (G0 based on G0 of endmembers) */
		gv = init_ss_db_gh(		EM_database,
								z_b,
								gv,
								SS_ref_db						);
	}
	else if ( strcmp(gv.research_group, "br") 	== 0 ){
		gv = init_em_db_br(		EM_database,
								z_b,											/** bulk rock informations 			*/
								gv,												/** global variables (e.g. Gamma) 	*/
								PP_ref_db						);

		/* Calculate solution phase data at given P-T conditions (G0 based on G0 of endmembers) */
		gv = init_ss_db_br(		EM_database,
								z_b,
								gv,
								SS_ref_db						);
	}



	return gv;
}


static atomic_int ds62_placeholder_warned = 0;

static void warn_ds62_placeholder_phases(	global_variable 	 gv,
											SS_ref  			*SS_ref_db		){

	static const char *ds62_placeholder_ss[] = {"liq_S26", "liq_G25w", "liqmn_R27", "fl_G25", "liq_W24d"};
	const int n_placeholder = sizeof(ds62_placeholder_ss) / sizeof(ds62_placeholder_ss[0]);

	if (gv.verbose == -1 || gv.EM_database != 8 || gv.EM_dataset != 62 || strcmp(gv.research_group, "tc") != 0){
		return;
	}
	if (atomic_load_explicit(&ds62_placeholder_warned, memory_order_relaxed) != 0){
		return;
	}

	char active[64] = "";
	for (int iss = 0; iss < gv.len_ss; iss++){
		if (SS_ref_db[iss].ss_flags[0] != 1){ continue; }
		for (int k = 0; k < n_placeholder; k++){
			if (strcmp(gv.SS_list[iss], ds62_placeholder_ss[k]) == 0){
				if (active[0] != '\0'){ strcat(active, ", "); }
				strcat(active, ds62_placeholder_ss[k]);
			}
		}
	}
	if (active[0] == '\0'){
		return;
	}
	if (atomic_exchange_explicit(&ds62_placeholder_warned, 1, memory_order_relaxed) != 0){
		return;
	}
	fprintf(stderr, "\n MAGEMin WARNING: solution phase(s) %s active with the \"all\" database and dataset ds62.\n", active);
	fprintf(stderr, " These models are calibrated for ds633+ and rely on liquid end-members (eskL, hemL, ruL) absent from ds62;\n");
	fprintf(stderr, " ds633 placeholder values are used for them. Results involving these phases are not thermodynamically consistent.\n");
	fprintf(stderr, " Deactivate them, or use dataset ds633 or newer. (This warning is printed once per session.)\n\n");
}


static atomic_int ksL_placeholder_warned = 0;

static void warn_ksL_placeholder_phase(	global_variable 	 gv,
										SS_ref  			*SS_ref_db		){

	if (gv.verbose == -1 || gv.EM_dataset == 636 || strcmp(gv.research_group, "tc") != 0){
		return;
	}
	const char *liq_name = (gv.EM_database == 8) ? "liq_W24d" : (gv.EM_database == 3) ? "liq" : NULL;
	if (liq_name == NULL || atomic_load_explicit(&ksL_placeholder_warned, memory_order_relaxed) != 0){
		return;
	}

	int active = 0;
	for (int iss = 0; iss < gv.len_ss; iss++){
		if (SS_ref_db[iss].ss_flags[0] == 1 && strcmp(gv.SS_list[iss], liq_name) == 0){ active = 1; break; }
	}
	if (active == 0 || atomic_exchange_explicit(&ksL_placeholder_warned, 1, memory_order_relaxed) != 0){
		return;
	}
	fprintf(stderr, "\n MAGEMin WARNING: solution phase %s active with dataset ds%d.\n", liq_name, gv.EM_dataset);
	fprintf(stderr, " This model relies on the liquid end-member ksL, which is only available in ds636;\n");
	fprintf(stderr, " ds636 placeholder values are used for it. Results involving this phase are not thermodynamically consistent.\n");
	fprintf(stderr, " Deactivate it, or use dataset ds636. (This warning is printed once per session.)\n\n");
}


/**
  Compute stable equilibrium at given Pressure, Temperature and bulk-rock composition
*/
	global_variable ComputeEquilibrium_Point( 	int 				 EM_database,
												io_data 			 input_data,
												bulk_info 	 		 z_b,
												global_variable 	 gv,

												simplex_data	    *splx_data,
												PP_ref  			*PP_ref_db,
												SS_ref  			*SS_ref_db,
												csd_phase_set  		*cp						){

	/** pointer array to objective functions 								*/
	obj_type 								SS_objective[gv.len_ss];	
	PC_type 								PC_read[gv.len_ss];
	P2X_type 								P2X_read[gv.len_ss];
	NLopt_type 								NLopt_opt[gv.len_ss];	

	if (strcmp(gv.research_group, "tc") 	== 0 ){
		TC_SS_objective_init_function(			SS_objective,
												gv								);

		TC_NLopt_opt_init(	        			NLopt_opt,
												gv								);

		TC_PC_init(	                    		PC_read,
												gv								);

		TC_P2X_init(	                		P2X_read,
												gv								);
	}
	else if (strcmp(gv.research_group, "sb") 	== 0 ){
		SB_SS_objective_init_function(			SS_objective,
												gv								);

		SB_NLopt_opt_init(	        			NLopt_opt,
												gv								);

		SB_PC_init(	                    		PC_read,
												gv								);
	}
	else if (strcmp(gv.research_group, "gh") 	== 0 ){
		GH_SS_objective_init_function(			SS_objective,
												gv								);

		GH_NLopt_opt_init(	        			NLopt_opt,
												gv								);

		GH_PC_init(	                    		PC_read,
												gv								);

		GH_P2X_init(	                		P2X_read,
												gv								);
		/* "sb" still has no P2X_read map: every codepath that reads it is
		   gated to exclude "sb" explicitly - see simplex_levelling.c */
	}
	else if (strcmp(gv.research_group, "br") 	== 0 ){
		BR_SS_objective_init_function(			SS_objective,
												gv								);

		BR_NLopt_opt_init(	        			NLopt_opt,
												gv								);

		BR_PC_init(	                    		PC_read,
												gv								);

		BR_P2X_init(	                		P2X_read,
												gv								);
	}

	/* DEW warm start: SS_ref_db is allocated once for the whole run (InitializeDatabases,
	   called before the point loop) and reused across every point, so a stale
	   dew_warm_ok==1 left over from the PREVIOUS point would wrongly let this point's very
	   first outer iteration skip the full multistart grid and warm-start from a different
	   point's converged composition. Cross-point continuity is not trusted here (P-T-X can
	   jump arbitrarily between points); only within-point, across-outer-iteration continuity
	   is - see NLopt_opt_DEW_function. */
	for (int iss = 0; iss < gv.len_ss; iss++){ SS_ref_db[iss].dew_warm_ok = 0; }

	gv = face_detect(						z_b,
											gv,
											PP_ref_db,
											SS_ref_db						);

	if (gv.face_n > 0 && strcmp(gv.research_group, "tc") == 0){
		for (int iss = 0; iss < gv.len_ss; iss++){
			if (SS_ref_db[iss].ss_flags[0] != 1){ continue; }
			int straddle = 0;
			for (int k = 0; k < SS_ref_db[iss].n_em && !straddle; k++){
				if (SS_ref_db[iss].z_em[k] == 1.0 && face_deviation(gv, SS_ref_db[iss].Comp[k]) > 1e-12){ straddle = 1; }
			}
			if (straddle){
				for (int k = 0; k < SS_ref_db[iss].n_em; k++){ SS_ref_db[iss].z_em[k] = 1.0; }
				ns_reduce_system(			gv,
											z_b,
											&SS_ref_db[iss]					);
			}
		}
	}

	warn_ds62_placeholder_phases(gv, SS_ref_db);
	warn_ksL_placeholder_phase(gv, SS_ref_db);

	/****************************************************************************************/
	/**                                   LEVELLING                                        **/
	/****************************************************************************************/
	// leveling mode = 0 is default, without using initial guess
	// leveling mode = 1 uses initial guess
	if (gv.leveling_mode == 1 && gv.face_n != 0){
		gv.leveling_mode = 0;
		for (int iss = 0; iss < gv.len_ss; iss++){
			SS_ref_db[iss].tot_pc[0] = 0;
			SS_ref_db[iss].id_pc[0]  = 0;
		}
	}
	if (gv.leveling_mode == 0){
		gv = Levelling(			z_b,										/** bulk rock informations 			*/
								gv,											/** global variables (e.g. Gamma) 	*/

								PC_read,
								P2X_read,
								SS_objective,
								splx_data,
								PP_ref_db,									/** pure phase database 			*/
								SS_ref_db,									/** solution phase database 		*/
								cp							);

	}
	else if (gv.leveling_mode == 1){
		gv = Initial_guess(		z_b,										/** bulk rock informations 			*/
								gv,											/** global variables (e.g. Gamma) 	*/

								PC_read,
								P2X_read,	
								splx_data,
								PP_ref_db,									/** pure phase database 			*/
								SS_ref_db,									/** solution phase database 		*/
								cp							);
	}
	else if (gv.leveling_mode == 2){
		gv = Metastable_calc(	z_b,										/** bulk rock informations 			*/
								gv,											/** global variables (e.g. Gamma) 	*/

								PC_read,
								P2X_read,	
								splx_data,
								PP_ref_db,									/** pure phase database 			*/
								SS_ref_db,									/** solution phase database 		*/
								cp							);
	}
	/****************************************************************************************/
	/**                            PARTITIONING GIBBS ENERGY                               **/
	/****************************************************************************************/
	if (gv.solver == 0){ 		/* Legacy solver only */

		gv.div 		= 0;
		gv.status 	= -1;

		/* initialize legacy solver using results of levelling phase */
		for (int i = 0; i < gv.len_ox; i++){
			gv.gam_tot[i] = gv.gam_tot_0[i];
		}	

		gv = LP(				z_b,									/** bulk rock informations 			*/
								gv,										/** global variables (e.g. Gamma) 	*/
								PC_read,
								P2X_read,

								SS_objective,
								NLopt_opt,
								splx_data,
								PP_ref_db,								/** pure phase database 			*/
								SS_ref_db,								/** solution phase database 		*/
								cp						);

	}
	else if (gv.solver == 1){	/* PGE + Legacy solver */

		if (z_b.T > gv.solver_switch_T){
			gv 		= PGE(			z_b,									/** bulk rock constraint 			*/ 
									gv,										/** global variables (e.g. Gamma) 	*/

									PC_read,
									SS_objective,
									NLopt_opt,
									splx_data,
									PP_ref_db,								/** pure phase database 			*/
									SS_ref_db,								/** solution phase database 		*/
									cp							);

		}

		/**
			Launch legacy solver (LP, Theriak-Domino like algorithm)
		*/ 
		if ((gv.div == 1 || z_b.T <= gv.solver_switch_T ) && gv.solver == 1){
			if (gv.verbose == 1){
				if (gv.div == 1){	
					printf("\n[PGE failed (residual: %+.4f, PT: [%+.5f,%+.5f])-> legacy solver...]\n",gv.BR_norm,z_b.P,z_b.T-273.15);
				}
				if (z_b.T <= gv.solver_switch_T){	
					printf("\n Low Temperature conditions (T < %+5f) -> legacy solver...\n",gv.solver_switch_T);
				}
			}
			gv.div 		= 0;
			gv.status 	= -1;

			/* initialize legacy solver using results of levelling phase */
			for (int i = 0; i < gv.len_ox; i++){
				gv.gam_tot[i] = gv.gam_tot_0[i];
			}	

			gv = LP(				z_b,									/** bulk rock informations 			*/
									gv,										/** global variables (e.g. Gamma) 	*/
									PC_read,
									P2X_read,

									SS_objective,
									NLopt_opt,
									splx_data,
									PP_ref_db,								/** pure phase database 			*/
									SS_ref_db,								/** solution phase database 		*/
									cp						);
		}
		else{	// here we compute the LP initial guess
			gv = run_LP_ig(					z_b,
											splx_data,
											gv,
													
											PP_ref_db,
											SS_ref_db			);
		}
	}
	else if (gv.solver == 2){
		for (int i = 0; i < gv.len_ss; i++){
			gv.n_ss_array[i] = 0;
		}

		double 	ig_liq = 0.0;
		int 	n_liq  = 0;
		int 	n_ss   = 0;

		for (int i = 0; i < gv.len_cp; i++){ 
			if (cp[i].ss_flags[1] == 1){
				gv.n_ss_array[cp[i].id] += 1;
				if (strcmp( gv.SS_list[cp[i].id], "liq")  == 0
				 || strcmp( gv.SS_list[cp[i].id], "liq_W14") == 0 || strcmp( gv.SS_list[cp[i].id], "liq_G16") == 0
				 || strcmp( gv.SS_list[cp[i].id], "liq_G25w") == 0 || strcmp( gv.SS_list[cp[i].id], "liqmn_R27") == 0 || strcmp( gv.SS_list[cp[i].id], "liq_S26") == 0 || strcmp( gv.SS_list[cp[i].id], "liq_W24d") == 0){
					ig_liq += cp[i].ss_n;
					n_liq  += 1;
				}
			}
		}

		for (int i = 0; i < gv.len_ss; i++){
			if (gv.n_ss_array[i] > n_ss){
				n_ss = gv.n_ss_array[i];
			}
		}

		gv.div 		= 0;
		gv.status 	= 0;

		/* initialize legacy solver using results of levelling phase */
		for (int i = 0; i < gv.len_ox; i++){
			gv.gam_tot[i] = gv.gam_tot_0[i];
		}	

		if (ig_liq > 0.25 || n_liq > 2 || n_ss > 6){
			gv 		= PGE(			z_b,									/** bulk rock constraint 			*/ 
									gv,										/** global variables (e.g. Gamma) 	*/
									PC_read,

									SS_objective,
									NLopt_opt,
									splx_data,
									PP_ref_db,								/** pure phase database 			*/
									SS_ref_db,								/** solution phase database 		*/
									cp							);

			if (gv.div == 1){
				if (gv.verbose == 1){
					printf("\n[PGE failed (residual: %+.4f, PT: [%+.5f,%+.5f])-> legacy solver...]\n",gv.BR_norm,z_b.P,z_b.T-273.15);
				}
				gv.div 		= 0;
				gv.status 	= -1;
				
				/* initialize legacy solver using results of levelling phase */
				for (int i = 0; i < gv.len_ox; i++){
					gv.gam_tot[i] = gv.gam_tot_0[i];
				}	

				gv = LP(				z_b,									/** bulk rock informations 			*/
										gv,										/** global variables (e.g. Gamma) 	*/
										PC_read,
										P2X_read,

										SS_objective,
										NLopt_opt,
										splx_data,
										PP_ref_db,								/** pure phase database 			*/
										SS_ref_db,								/** solution phase database 		*/
										cp						);
			}
			else{	// here we compute the LP initial guess
				gv = run_LP_ig(					z_b,
												splx_data,
												gv,
														
												PP_ref_db,
												SS_ref_db			);
			}
		}
		else{

			gv.div 		= 0;
			gv.status 	= 0;

			/* initialize legacy solver using results of levelling phase */
			for (int i = 0; i < gv.len_ox; i++){
				gv.gam_tot[i] = gv.gam_tot_0[i];
			}	

			gv = LP(				z_b,									/** bulk rock informations 			*/
									gv,										/** global variables (e.g. Gamma) 	*/
									PC_read,
									P2X_read,

									SS_objective,
									NLopt_opt,
									splx_data,
									PP_ref_db,								/** pure phase database 			*/
									SS_ref_db,								/** solution phase database 		*/
									cp						);
		}
	}
	else if (gv.solver == 3){
		gv.div 		= 0;
		gv.status 	= -1;

		/* initialize legacy solver using results of levelling phase */
		for (int i = 0; i < gv.len_ox; i++){
			gv.gam_tot[i] = gv.gam_tot_0[i];
		}	
	
		gv = LP_metastable(		z_b,									/** bulk rock informations 			*/
								gv,										/** global variables (e.g. Gamma) 	*/
								PC_read,
								P2X_read,

								SS_objective,
								NLopt_opt,
								splx_data,
								PP_ref_db,								/** pure phase database 			*/
								SS_ref_db,								/** solution phase database 		*/
								cp						);

		if (gv.verbose == 1){
			printf("  Metastable calculation, no minimization (solver option = 3)\n");
		}
	}
	else{
		printf("  Wrong solver option: should be 0 (legacy) or 1 (PGE & legacy)");
	}

	gv = final_Newton(					z_b,
										gv,
										PC_read,
										PP_ref_db,
										SS_ref_db,
										cp						);

	if (gv.face_n < 0){
		gv.status = 5;
	}

	if (gv.verbose == 1){
		gv = check_PC_driving_force( 	z_b,							/** bulk rock constraint 			*/ 
										gv,								/** global variables (e.g. Gamma) 	*/

										PP_ref_db,						/** pure phase database 			*/ 
										SS_ref_db,
										cp				); 	
		printf("\n\n\n");									
		printf("╔═════════════════════════════════════════════════════════════╗\n");
		printf("║                       COMPUTATION SUMMARY                   ║\n");
		printf("╚═════════════════════════════════════════════════════════════╝\n\n");
		printf(" Total number of computed pseudocompounds during iterations\n");
		printf("══════════════════════════════════════════════════════════════\n");
		for (int i = 0; i < gv.len_ss; i++){
			printf("%5s n_Ppc : %5d\n",gv.SS_list[i],SS_ref_db[i].id_Ppc);
		}
		printf("\n");
	

		printf(" Alg | ite  | duration   |  MASS norm | Gamma norm | Gibbs sys\n");
		printf("══════════════════════════════════════════════════════════════\n");

		for (int i = 0; i < gv.global_ite; i++){	
			if (gv.Alg[i] == 0){
				printf(" LP  | %4d | %+10f | %+10f | %+10f | %+10f\n",i,gv.ite_time[i],gv.PGE_mass_norm[i],gv.gamma_norm[i],gv.gibbs_ev[i]);
			}
			if (gv.Alg[i] == 1){
				printf(" PGE | %4d | %+10f | %+10f | %+10f | %+10f\n",i,gv.ite_time[i],gv.PGE_mass_norm[i],gv.gamma_norm[i],gv.gibbs_ev[i]);
			}	
			if (gv.Alg[i+1] - gv.Alg[i] == 1){
				printf("-----------------------------------------------------------------\n");
				printf("                          SWITCH FROM LP TO PGE                  \n");
				printf("-----------------------------------------------------------------\n");
			}
			if (gv.Alg[i+1] - gv.Alg[i] == -1 && i < gv.global_ite - 1){
				printf("-----------------------------------------------------------------\n");
				printf("                          SWITCH FROM PGE TO LP                  \n");
				printf("-----------------------------------------------------------------\n");
			}					
		}
		printf("\n");
	}

	return gv;
}

static global_variable load_equilibrium_state(	bulk_info 	 		 z_b,
												global_variable 	 gv,
												SS_ref  			*SS_ref_db,
												csd_phase_set  		*cp,
												PC_type 			*PC_read,
												int 				 n_ss,
												int 				*ss_ids,
												double 				*ss_x,
												double 				*ss_n,
												int 				 n_pp,
												int 				*pp_ids,
												double 				*pp_n,
												double 				*gam				){

	gv.fn_from_state = 1;
	gv.status 		 = 0;
	gv.div 			 = 0;
	for (int j = 0; j < gv.len_ox; j++){
		gv.gam_tot[j] 	= gam[j];
		gv.gam_tot_0[j] = gam[j];
	}

	int off = 0;
	for (int q = 0; q < n_ss && q < gv.max_n_cp; q++){
		int ph_id = ss_ids[q];

		for (int k = 0; k < SS_ref_db[ph_id].n_xeos; k++){
			SS_ref_db[ph_id].iguess[k] = ss_x[off + k];
		}
		off += SS_ref_db[ph_id].n_xeos;

		SS_ref_db[ph_id] = rotate_hyperplane(			gv,
														SS_ref_db[ph_id]				);
		SS_ref_db[ph_id] = PC_function(					gv,
														PC_read,
														SS_ref_db[ph_id],
														z_b,
														ph_id							);
		SS_ref_db[ph_id] = SS_UPDATE_function(			gv,
														SS_ref_db[ph_id],
														z_b,
														gv.SS_list[ph_id]				);

		strcpy(cp[q].name,gv.SS_list[ph_id]);
		cp[q].split 		= 0;
		cp[q].id 			= ph_id;
		cp[q].n_xeos		= SS_ref_db[ph_id].n_xeos;
		cp[q].n_em			= SS_ref_db[ph_id].n_em;
		cp[q].n_sf			= SS_ref_db[ph_id].n_sf;
		cp[q].ss_flags[0] 	= 1;
		cp[q].ss_flags[1] 	= 1;
		cp[q].ss_flags[2] 	= 0;
		for (int k = 0; k < SS_ref_db[ph_id].n_xeos; k++){
			cp[q].xeos[k]   = SS_ref_db[ph_id].iguess[k];
			cp[q].dguess[k] = SS_ref_db[ph_id].iguess[k];
		}
		copy_to_cp(										q,
														ph_id,
														gv,
														SS_ref_db,
														cp								);
		cp[q].ss_n 			= ss_n[q];

		gv.n_solvi[ph_id]  += 1;
		gv.len_cp 		   += 1;
		gv.n_cp_phase 	   += 1;
		gv.n_phase 		   += 1;
	}

	for (int q = 0; q < n_pp; q++){
		gv.pp_flags[pp_ids[q]][1] 	= 1;
		gv.pp_flags[pp_ids[q]][2] 	= 0;
		gv.pp_n[pp_ids[q]] 			= pp_n[q];
		gv.n_pp_phase 			   += 1;
		gv.n_phase 				   += 1;
	}

	return gv;
}

static int init_PC_read(						global_variable 	 gv,
												PC_type 			*PC_read			){
	if (strcmp(gv.research_group, "tc") == 0){
		TC_PC_init(									PC_read,
													gv								);
	}
	else if (strcmp(gv.research_group, "sb") == 0){
		SB_PC_init(									PC_read,
													gv								);
	}
	else if (strcmp(gv.research_group, "br") == 0){
		BR_PC_init(									PC_read,
													gv								);
	}
	else{
		return 0;
	}
	return 1;
}

	global_variable ComputeEquilibrium_FromState(	bulk_info 	 		 z_b,
													global_variable 	 gv,
													PP_ref  			*PP_ref_db,
													SS_ref  			*SS_ref_db,
													csd_phase_set  		*cp,
													int 				 n_ss,
													int 				*ss_ids,
													double 				*ss_x,
													double 				*ss_n,
													int 				 n_pp,
													int 				*pp_ids,
													double 				*pp_n,
													double 				*gam				){

	PC_type 								PC_read[gv.len_ss];

	if (!init_PC_read(gv, PC_read) || n_ss + n_pp > gv.len_ox){
		gv.status 	 = -1;
		gv.fn_status = -1;
		return gv;
	}
	gv = load_equilibrium_state(					z_b,
													gv,
													SS_ref_db,
													cp,
													PC_read,
													n_ss,
													ss_ids,
													ss_x,
													ss_n,
													n_pp,
													pp_ids,
													pp_n,
													gam								);

	gv = final_Newton(								z_b,
													gv,
													PC_read,
													PP_ref_db,
													SS_ref_db,
													cp								);
	if (gv.fn_status <= 0){ gv.status = -1; }

	return gv;
}


	global_variable ComputeEquilibrium_SectionFromState(	bulk_info 	 		 z_b,
														global_variable 	 gv,
														PP_ref  			*PP_ref_db,
														SS_ref  			*SS_ref_db,
														csd_phase_set  		*cp,
														int 				 n_ss,
														int 				*ss_ids,
														double 				*ss_x,
														double 				*ss_n,
														int 				 n_pp,
														int 				*pp_ids,
														double 				*pp_n,
														double 				*gam				){

	PC_type 								PC_read[gv.len_ss];
	double 									P = z_b.P;
	double 									T = z_b.T;

	gv.sec_P = P;
	gv.sec_T = T;
	if (gv.sec_mode < 1 || gv.sec_mode > 8){
		gv.status 	 = -1;
		gv.fn_status = -1;
		return gv;
	}
	int n_free = (gv.sec_mode == 1 || gv.sec_mode == 7 || gv.sec_mode == 8) ? 2 : 1;
	if (!init_PC_read(gv, PC_read) || n_ss + n_pp > gv.len_ox + n_free){
		gv.status 	 = -1;
		gv.fn_status = -1;
		return gv;
	}
	gv = load_equilibrium_state(					z_b,
													gv,
													SS_ref_db,
													cp,
													PC_read,
													n_ss,
													ss_ids,
													ss_x,
													ss_n,
													n_pp,
													pp_ids,
													pp_n,
													gam								);

	gv = final_Newton_section(						z_b,
													gv,
													PC_read,
													PP_ref_db,
													SS_ref_db,
													cp,
												   &P,
												   &T								);
	if (gv.fn_status <= 0){ gv.status = -1; }
	else{
		gv.sec_P = P;
		gv.sec_T = T;
	}

	return gv;
}


/** 
  	Get command line options
*/
global_variable ReadCommandLineOptions(	global_variable 	 gv,
										bulk_info 			*z_b,		
										int 				 argc, 
										char 			   **argv
){
	int i;
	static ko_longopt_t longopts[] = {
		{ "Verb", 		ko_optional_argument, 301 },
		{ "rg",  		ko_optional_argument, 312 },
		{ "db", 		ko_optional_argument, 302 },
		{ "ds", 		ko_optional_argument, 309 },
		{ "File", 		ko_optional_argument, 303 },
		{ "n_points ",	ko_optional_argument, 304 },
		{ "test",  		ko_optional_argument, 305 },
		{ "Temp", 		ko_optional_argument, 306 },
		{ "Pres",  		ko_optional_argument, 307 },
		{ "Phase",  	ko_optional_argument, 308 },
		{ "Gam",  		ko_optional_argument, 310 },
		{ "Bulk", 		ko_optional_argument, 311 },
        { "version",    ko_optional_argument, 314 },
        { "help",    	ko_optional_argument, 315 },
        { "solver",    	ko_optional_argument, 316 },
        { "out_matlab", ko_optional_argument, 318 },
        { "sys_in",    	ko_optional_argument, 317 },
        { "buffer",    	ko_optional_argument, 319 },
        { "buffer_n",   ko_optional_argument, 320 },
     	{ "limitCaOpx", ko_optional_argument, 321 },
     	{ "CaOpxLim",   ko_optional_argument, 326 },
     	{ "fluidSpec",  ko_optional_argument, 322 },
     	{ "mbCpx",  	ko_optional_argument, 323 },
		{ "mbIlm",  	ko_optional_argument, 324 },
		{ "mpSp",  		ko_optional_argument, 327 },
		{ "mpIlm",  	ko_optional_argument, 328 },
		{ "ig_ed",  	ko_optional_argument, 329 },
		{ "SB_eos",  	ko_optional_argument, 330 },
		{ "SB_eos_cor", ko_optional_argument, 331 },
		{ "DEW_solve_algorithm", ko_optional_argument, 333 },
		{ "warm_start", ko_optional_argument, 334 },
		{ "n_mu_fix",   ko_optional_argument, 335 },
		{ "mu_fix_idx", ko_optional_argument, 336 },
		{ "mu_fix_val", ko_optional_argument, 337 },
		{ "ss_solver",  ko_optional_argument, 338 },
		{ "final_Newton_step", ko_optional_argument, 339 },
    	{ NULL, 0, 0 }
	};
	ketopt_t opt = KETOPT_INIT;

	int    c;
	while ((c = ketopt(&opt, argc, argv, 1, "", longopts)) >= 0) {
		if 		(c == 314){ printf("MAGEMin %20s\n",gv.version ); exit(0); 	}	
		else if (c == 315){ print_help( gv ); 					  exit(0); 	}	
        else if	(c == 301){ gv.verbose  		= atoi(opt.arg);			} 	
		else if (c == 309){ gv.EM_dataset		= atoi(opt.arg);			}
		else if (c == 321){ gv.limitCaOpx   	= atoi(opt.arg);			} 	
		else if (c == 326){ gv.CaOpxLim	   		= strtold(opt.arg,NULL); 	} 	
		else if (c == 322){ gv.fluidSpec    	= atoi(opt.arg);			} 	
		else if (c == 323){ gv.mbCpx   			= atoi(opt.arg);			} 	
		else if (c == 324){ gv.mbIlm   			= atoi(opt.arg);			} 
		else if (c == 327){ gv.mpSp   			= atoi(opt.arg);			} 	
		else if (c == 328){ gv.mpIlm   			= atoi(opt.arg);			} 		
		else if (c == 329){ gv.ig_ed   			= atoi(opt.arg);			}
		else if (c == 330){ gv.SB_eos   			= atoi(opt.arg);			}
		else if (c == 331){ gv.SB_eos_cor			= atoi(opt.arg);			}
		else if (c == 333){ gv.DEW_solve_algorithm	= atoi(opt.arg);			}
		else if (c == 334){ gv.warm_start			= atoi(opt.arg);			}
		else if (c == 335){ gv.n_mu_fix			= atoi(opt.arg);			}
		else if (c == 336){
			char *p = strtok(opt.arg,",");
			size_t i = 0;
			while(p && i<(size_t)gv.maxlen_ox) {
					gv.mu_fix_idx[i++] = atoi(p);
					p = strtok(NULL, ",");
			}
		}
		else if (c == 337){
			char *p = strtok(opt.arg,",");
			size_t i = 0;
			while(p && i<(size_t)gv.maxlen_ox) {
					gv.mu_fix_val[i++] = strtold(p,NULL);
					p = strtok(NULL, ",");
			}
		}
		else if (c == 316){ gv.solver   		= atoi(opt.arg);			}
		else if (c == 338){ gv.ss_solver   		= atoi(opt.arg);			}																		
		else if (c == 339){ gv.final_Newton_step = atoi(opt.arg);			}
		else if (c == 318){ gv.output_matlab   	= atoi(opt.arg); 			}																		
		else if (c == 304){ gv.n_points 		= atoi(opt.arg); 	 		}
		else if (c == 305){ gv.test  			= atoi(opt.arg); 			}
		else if (c == 320){ gv.buffer_n 		= strtold(opt.arg,NULL); 	}
		else if (c == 306){ z_b->T				= strtold(opt.arg,NULL)+273.15;}
		else if (c == 307){ z_b->P 				= strtold(opt.arg,NULL); 	}

		else if (c == 312){ snprintf(gv.research_group, len_gv_research_group, "%s", opt.arg);	}
		else if (c == 319){ snprintf(gv.buffer, len_gv_buffer, "%s", opt.arg);					} 	
		else if (c == 303){ snprintf(gv.File, len_gv_file, "%s", opt.arg);		 				}
		else if (c == 302){ snprintf(gv.db, len_gv_db, "%s", opt.arg);		 					}
		else if (c == 317){ snprintf(gv.sys_in, len_gv_sys_in, "%s", opt.arg);		 			}

		else if (c == 310){
			char *p = strtok(opt.arg,",");
			size_t i = 0;
			while(p && i<(size_t)gv.maxlen_ox) {
					gv.arg_gamma[i++] = atof(p);
					p = strtok(NULL, ",");
			}
			if (gv.verbose == 1){
				printf("--Gam  	      : Gamma           = ");
				for (int j = 0; j < gv.maxlen_ox; j++){
					printf("%g ", gv.arg_gamma[j]);
				}
				printf(" dG \n");
			}
		 }
		else if (c == 311){
			char *p  = strtok(opt.arg,",");
			size_t i = 0;
			while(p && i<(size_t)gv.maxlen_ox) {
					gv.arg_bulk[i++] = atof(p);
					p = strtok(NULL, ",");
			}
			if (gv.verbose == 1){
				printf("--Bulk  	 : Bulk         = ");
				for (int j = 0; j < gv.maxlen_ox; j++){
					printf("%g ", gv.arg_bulk[j]);
				}
				printf(" \n");
			}
		 }
	}

	return gv;
} 

/** 
  	Get command line options
*/
global_variable SetupDatabase(			global_variable 	 gv,
										bulk_info 			*z_b	){


	// checks if research group is correct, otherwise sets to default
	if 	( strcmp(gv.research_group, "tc") 	== 0 || strcmp(gv.research_group, "sb") == 0 || strcmp(gv.research_group, "br") == 0 ){ //|| strcmp(gv.research_group, "gh") == 0 
	}
	else{
		printf(" WARNING: Unknown research group '%s' has been provided, setting default one 'tc'\n",gv.research_group);
		strcpy(gv.research_group,"tc");
	}


	// Set default option if provided dataset is wrong
	if 	( strcmp(gv.research_group, "tc") 	== 0 ){

		// checks if the end-member dataset option arg is correct, otherwise sets to default
		if 	(gv.EM_dataset 	== -1 || gv.EM_dataset 	== 62  || gv.EM_dataset	== 633  || gv.EM_dataset == 634 || gv.EM_dataset == 635 || gv.EM_dataset == 636){
		}
		else{
			gv.EM_dataset = -1;
			printf(" WARNING: Unknown dataset '%d' has been provided, setting default one\n",gv.EM_dataset);
		}

		if 	(strcmp(gv.db,    "mpf") 	== 0){
			gv.EM_database = -1;
		}
		/* set-up database acronym here*/
		else if (strcmp(gv.db, "mp") 	== 0){
			gv.EM_database = 0;
		}
		else if (strcmp(gv.db, "mb") 	== 0){
			gv.EM_database = 1;
		}
		else if (strcmp(gv.db, "mbe") 	== 0){
			gv.EM_database = 11;
		}
		else if (strcmp(gv.db, "ig") 	== 0){
			gv.EM_database = 2;
		}
		else if (strcmp(gv.db, "igd") 	== 0){
			gv.EM_database = 22;
		}
		else if (strcmp(gv.db, "igad") 	== 0){
			gv.EM_database = 3;
		}
		else if (strcmp(gv.db, "igaw") 	== 0){
			gv.EM_database = 10;
		}
		else if (strcmp(gv.db, "um") 	== 0){
			gv.EM_database = 4;
		}
		else if (strcmp(gv.db, "ume") 	== 0){
			gv.EM_database = 5;
		}
		else if (strcmp(gv.db, "mtl") 	== 0){
			gv.EM_database = 6;
		}
		else if (strcmp(gv.db, "mpe") 	== 0){
			gv.EM_database = 7;
		}
		else if (strcmp(gv.db, "all") 	== 0){
			gv.EM_database = 8;
		}
		else {
			printf(" No or wrong database acronym has been provided, using default (metapelite [mp])\n");
			strcpy(gv.db, "mp");
			gv.EM_database = 0;
		}
	}
	else if( strcmp(gv.research_group, "sb") == 0 ){
		gv.mbCpx = 0;
		if (gv.solver != 0){
			gv.solver = 0;
			if (gv.verbose == 1){
				printf(" INFO: Solver option is not available for Stixrude & Lithgow-Bertelloni 2011 dataset -> LP is used\n");
			}
		}

		// checks if the end-member dataset option arg is correct, otherwise sets to default
		if 	(gv.EM_dataset 	== -1 || gv.EM_dataset 	== 2011 || gv.EM_dataset == 2021 || gv.EM_dataset == 2024){
		}
		else{
			gv.EM_dataset = -1;
			printf(" WARNING: Unknown dataset '%d' has been provided, setting default one\n",gv.EM_dataset);
		}

		/* set-up database acronym here*/
		if 		(strcmp(gv.db, "sb11") 	== 0){
			gv.EM_database = 0;
		}
		else if 		(strcmp(gv.db, "sb21") 	== 0){
			gv.EM_database = 1;
		} 
		else if 		(strcmp(gv.db, "sb24") 	== 0){
			gv.EM_database = 2;
		} 
		else {
			if (gv.verbose == 1){
				printf(" No or wrong database acronym has been provided, using default Stixrude & Lithgow-Bertelloni 2011([sb11])\n");
			}
			strcpy(gv.db, "sb11");
			gv.EM_database = 0;
		}

		SB_set_eos_formulation(gv.SB_eos);
		SB_set_eos_correction(gv.SB_eos_cor);
	}
	else if( strcmp(gv.research_group, "gh") == 0 ){
		/* Beta testt: solved via the same LP-only path as "sb" */
		if (gv.solver != 0){
			gv.solver = 0;
			if (gv.verbose == 1){
				printf(" INFO: Solver option is not available for the 'gh' (Ghiorso/MELTS) database -> LP is used\n");
			}
		}

		gv.EM_dataset = 1;

		if 		(strcmp(gv.db, "xMELTS") 	== 0){
			gv.EM_database = 0;
		}
		else if (strcmp(gv.db, "rMELTS") 	== 0){
			gv.EM_database = 1;
		}
		else if (strcmp(gv.db, "pMELTS") 	== 0){
			gv.EM_database = 2;
		}
		else {
			if (gv.verbose == 1){
				printf(" No or wrong database acronym has been provided, using default Ghiorso xMELTS([xMELTS])\n");
			}
			strcpy(gv.db, "xMELTS");
			gv.EM_database = 0;
		}
	}
	else if( strcmp(gv.research_group, "br") == 0 ){
		if (gv.solver != 0){
			gv.solver = 0;
			if (gv.verbose == 1){
				printf(" INFO: Solver option is not available for the 'br' (Berman) database -> LP is used\n");
			}
		}

		gv.EM_dataset = 1;

		if 		(strcmp(gv.db, "po") 	== 0){
			gv.EM_database = 0;
		}
		else {
			if (gv.verbose == 1){
				printf(" No or wrong database acronym has been provided, using default Pourteau et al. 2014 ([po])\n");
			}
			strcpy(gv.db, "po");
			gv.EM_database = 0;
		}
	}

	if (gv.verbose == 2){
		printf("\n");	
		printf("--verbose     : verbose              = %i \n", 	 	   		gv.verbose			);
		printf("--rg          : research group       = %s \n", 	 	  		gv.research_group	);
		printf("--db          : database             = %s \n", 	 	   		gv.db				);
		printf("--ds          : dataset              = %d \n", 	 	    	gv.EM_dataset		);

		printf("--sys_in      : sys_in               = %s \n", 	 	   		gv.sys_in			);
		printf("--Temp        : Temperature          = %f C \n",            z_b->T-273.15000	);
		printf("--Pres        : Pressure             = %f kbar \n", 		z_b->P				);

		printf("--File        : File                 = %s \n", 	 	   		gv.File				);
		printf("--n_points    : n_points             = %i \n", 	 	   		gv.n_points			);
		printf("--test        : Test                 = %i \n", 	 	  		gv.test				);
		printf("--buffer      : buffer               = %s \n", 	 	   		gv.buffer			);
		printf("--buffer_n    : buffer_n             = %f \n", 				gv.buffer_n			);

		printf("--solver      : solver               = %i \n", 	 	   		gv.solver			);
		printf("--ss_solver   : ss_solver            = %i \n", 	 	   		gv.ss_solver		);
		printf("--final_Newton_step: final_Newton_step = %i \n", 	 	   	gv.final_Newton_step	);

		printf("--limitCaOpx  : limitCaOpx           = %i \n", 	 	   		gv.limitCaOpx		);
		printf("--CaOpxLim    : CaOpxLim             = %f \n", 	 	   		gv.CaOpxLim			);
		printf("--fluidSpec   : fluidSpec            = %i \n", 	 	   		gv.fluidSpec		);
		printf("--mbCpx       : mbCpx                = %i \n", 	 	   		gv.mbCpx			);
		printf("--mbIlm       : mbIlm                = %i \n", 	 	   		gv.mbIlm			);
		printf("--mpSp        : mpSp                 = %i \n", 	 	   		gv.mpSp				);
		printf("--mpIlm       : mpIlm                = %i \n", 	 	   		gv.mpIlm			);
		printf("--ig_ed       : ig_ed                = %i \n", 	 	   		gv.ig_ed			);
		printf("--DEW_solve_algorithm: DEW_solve_algorithm = %i \n", 	 	   	gv.DEW_solve_algorithm	);
		printf("--warm_start  : warm_start            = %i \n", 	 	   		gv.warm_start		);

		printf("--out_matlab  : out_matlab           = %i \n", 	 	   		gv.output_matlab	);
	}
	return gv;
}	
/** 
  Initiatizes the endmember and solid solution databases and adds them to a single struct
**/
Databases InitializeDatabases(	global_variable gv, 
								int 			EM_database
){
	Databases 	DB;

	/* Allocate pure-phase database (to get gbase, comp and factor) 				*/
	DB.PP_ref_db = malloc ((gv.len_pp) 		* sizeof(PP_ref));
	
	/** 
		Allocate memory for each solution phase according to their specificities (n_em, sf etc) 
	*/

	SS_init_type 				SS_init[gv.len_ss];


	if 	( strcmp(gv.research_group, "tc") 	== 0 ){
		TC_SS_init(	        	    SS_init,
									gv				);
	}
	else if (strcmp(gv.research_group, "sb") == 0 ){
		SB_SS_init(	        	    SS_init,
									gv				);
	}
	else if (strcmp(gv.research_group, "gh") == 0 ){
		GH_SS_init(	        	    SS_init,
									gv				);
	}
	else if (strcmp(gv.research_group, "br") == 0 ){
		BR_SS_init(	        	    SS_init,
									gv				);
	}

	DB.SS_ref_db = calloc ((gv.len_ss), 		  sizeof(SS_ref));
	for (int iss = 0; iss < gv.len_ss; iss++){

		DB.SS_ref_db[iss] = G_SS_init_EM_function(		SS_init,	
														iss,	
														DB.SS_ref_db[iss],
														gv.SS_list[iss], 
														gv						);
	}

	if (strcmp(gv.research_group, "tc") == 0){
		TC_NS_init(										gv,
														DB.SS_ref_db			);
	}
	else if (strcmp(gv.research_group, "sb") == 0){
		SB_NS_init(										gv,
														DB.SS_ref_db			);
	}
	else if (strcmp(gv.research_group, "br") == 0){
		BR_NS_init(										gv,
														DB.SS_ref_db			);
	}
	else if (strcmp(gv.research_group, "gh") == 0){
		GH_NS_init(										gv,
														DB.SS_ref_db			);
	}

	/* Allocate memory of the considered set of phases 								*/
	DB.cp 		 = malloc ((gv.max_n_cp) 	* sizeof(csd_phase_set)); 
	for (int iss = 0; iss < gv.max_n_cp; iss++){
		DB.cp[iss] = CP_INIT_function(		DB.cp[iss], 
											gv									);
	}

	/* Allocate memory for the stable phase equilibrium 							*/
	DB.sp 		 = malloc (1 	* sizeof(stb_system)); 
	DB.sp[0] 	 = SP_INIT_function(		DB.sp[0], gv						);

	/* Endmember names */
	if (strcmp(gv.research_group, "tc") == 0){
		DB.EM_names  =	get_EM_DB_names_tc(		gv									);
	}
	else if (strcmp(gv.research_group, "sb") == 0){
		DB.EM_names  =	get_EM_DB_names_sb(		gv									);
	}
	else if (strcmp(gv.research_group, "gh") == 0){
		DB.EM_names  =	get_EM_DB_names_gh(		gv									);
	}
	else if (strcmp(gv.research_group, "br") == 0){
		DB.EM_names  =	get_EM_DB_names_br(		gv									);
	}


	/* DEW2019 aqueous species names */
	DB.DEW_names =	get_DEW_DB_names(		gv									);

	/* Create endmember Hashtable */
	register_EM_table(gv.research_group, gv.EM_dataset, DB.EM_names, gv.n_em_db);

	/* Create DEW2019 aqueous species Hashtable */
	register_DEW_table(DB.DEW_names, gv.n_dew_db);

	return DB;
}

/** 
  Free the memory associated with the databases
**/
void FreeDatabases(		global_variable gv,
						Databases 		DB,
						bulk_info 	 	z_b,
						simplex_data   *splx_data	){
	int i, j, n_cat, n_xeos, n_em, n_sf, n_ox, n_pc, n_Ppc, n_cp, sym, ndif, pp, ss;

	/*  ==================== SP ==============================  */
	n_ox = gv.len_ox;

	for ( i = 0; i < n_ox; i++){
		if  (DB.sp[0].oxides[i]				!=NULL)  free( DB.sp[0].oxides[i] 			);	
		if  (DB.sp[0].elements[i]			!=NULL)  free( DB.sp[0].elements[i] 		);
	}
	for ( i = 0; i < n_ox + 2; i++){
		if  (DB.sp[0].ph[i]					!=NULL)  free( DB.sp[0].ph[i] 				);
		if  (DB.sp[0].sol_name[i]			!=NULL)  free( DB.sp[0].sol_name[i] 		);
	}

	for ( i = 0; i < n_ox + 2; i++){
		if  (DB.sp[0].PP[i].Comp			!=NULL)  free( DB.sp[0].PP[i].Comp 			);
		if  (DB.sp[0].PP[i].Comp_wt			!=NULL)  free( DB.sp[0].PP[i].Comp_wt 		);	
		if  (DB.sp[0].PP[i].Comp_apfu		!=NULL)  free( DB.sp[0].PP[i].Comp_apfu		);	
	}

	int n_max_pc_free = (gv.len_ox*3 > gv.max_ss_size_cp) ? gv.len_ox*3 : gv.max_ss_size_cp;

	for ( i = 0; i < n_ox + 2; i++){
		if  (DB.sp[0].SS[i].Comp			!=NULL)  free( DB.sp[0].SS[i].Comp 			);
		if  (DB.sp[0].SS[i].Comp_wt			!=NULL)  free( DB.sp[0].SS[i].Comp_wt 		);
		if  (DB.sp[0].SS[i].Comp_apfu		!=NULL)  free( DB.sp[0].SS[i].Comp_apfu		);
		if  (DB.sp[0].SS[i].compVariables	!=NULL)  free( DB.sp[0].SS[i].compVariables );
		if  (DB.sp[0].SS[i].siteFractions	!=NULL)  free( DB.sp[0].SS[i].siteFractions );
		if  (DB.sp[0].SS[i].emFrac			!=NULL)  free( DB.sp[0].SS[i].emFrac 		);
		if  (DB.sp[0].SS[i].emFrac_wt		!=NULL)  free( DB.sp[0].SS[i].emFrac_wt 	);
		if  (DB.sp[0].SS[i].emChemPot		!=NULL)  free( DB.sp[0].SS[i].emChemPot 	);
		if  (DB.sp[0].SS[i].molality		!=NULL)  free( DB.sp[0].SS[i].molality 	);
		if  (DB.sp[0].SS[i].activity		!=NULL)  free( DB.sp[0].SS[i].activity 	);
		for ( j = 0; j < n_max_pc_free; j++){
			if  (DB.sp[0].SS[i].compVariablesNames[j]	!=NULL)  free( DB.sp[0].SS[i].compVariablesNames[j] 	);	
			if  (DB.sp[0].SS[i].siteFractionsNames[j]	!=NULL)  free( DB.sp[0].SS[i].siteFractionsNames[j] 	);	
			if  (DB.sp[0].SS[i].emNames[j]				!=NULL)  free( DB.sp[0].SS[i].emNames[j] 				);	
			if  (DB.sp[0].SS[i].emComp[j]				!=NULL)  free( DB.sp[0].SS[i].emComp[j] 				);	
			if  (DB.sp[0].SS[i].emComp_wt[j]			!=NULL)  free( DB.sp[0].SS[i].emComp_wt[j] 				);
			if  (DB.sp[0].SS[i].emComp_apfu[j]			!=NULL)  free( DB.sp[0].SS[i].emComp_apfu[j] 			);	
		}
		if  (DB.sp[0].SS[i].compVariablesNames	!=NULL)  free( DB.sp[0].SS[i].compVariablesNames );	
		if  (DB.sp[0].SS[i].siteFractionsNames	!=NULL)  free( DB.sp[0].SS[i].siteFractionsNames );	
		if  (DB.sp[0].SS[i].emNames				!=NULL)  free( DB.sp[0].SS[i].emNames 			);	
		if  (DB.sp[0].SS[i].emComp				!=NULL)  free( DB.sp[0].SS[i].emComp 			);	
		if  (DB.sp[0].SS[i].emComp_wt			!=NULL)  free( DB.sp[0].SS[i].emComp_wt 		);	
		if  (DB.sp[0].SS[i].emComp_apfu			!=NULL)  free( DB.sp[0].SS[i].emComp_apfu		);	
	}

	/* free metastable assemblage */
	for ( i = 0; i < gv.max_n_mSS; i++){
		if  (DB.sp[0].mSS[i].comp_Ppc		!=NULL)  free( DB.sp[0].mSS[i].comp_Ppc		);
		if  (DB.sp[0].mSS[i].p_Ppc			!=NULL)  free( DB.sp[0].mSS[i].p_Ppc		);
		if  (DB.sp[0].mSS[i].mu_Ppc			!=NULL)  free( DB.sp[0].mSS[i].mu_Ppc		);
		if  (DB.sp[0].mSS[i].xeos_Ppc		!=NULL)  free( DB.sp[0].mSS[i].xeos_Ppc		);
		if  (DB.sp[0].mSS[i].info			!=NULL)  free( DB.sp[0].mSS[i].info			);
		if  (DB.sp[0].mSS[i].ph_name		!=NULL)  free( DB.sp[0].mSS[i].ph_name		);
		if  (DB.sp[0].mSS[i].ph_type		!=NULL)  free( DB.sp[0].mSS[i].ph_type		);
	}

	free(DB.sp[0].PP);
	free(DB.sp[0].SS);
	free(DB.sp[0].mSS);

	free(DB.sp[0].oxides);
	free(DB.sp[0].elements);
	free(DB.sp[0].ph);
	free(DB.sp[0].sol_name);

	free(DB.sp[0].bulk);
	free(DB.sp[0].gamma);
	free(DB.sp[0].bulk_S);
	free(DB.sp[0].bulk_M);
	free(DB.sp[0].bulk_F);

	free(DB.sp[0].bulk_wt);
	free(DB.sp[0].bulk_S_wt);
	free(DB.sp[0].bulk_M_wt);
	free(DB.sp[0].bulk_F_wt);
	free(DB.sp[0].ph_frac);
	free(DB.sp[0].ph_frac_wt);
	free(DB.sp[0].ph_frac_1at);
	free(DB.sp[0].ph_frac_vol);

	free(DB.sp[0].ph_id);
	free(DB.sp[0].ph_id_db);
	free(DB.sp[0].ph_type);
	free(DB.sp[0].MAGEMin_ver);
	free(DB.sp[0].buffer);
	free(DB.sp[0].dataset);
	free(DB.sp[0].database);


	/*  ==================== CP ==============================  */
	n_cp = gv.max_n_cp;
	for (i = 0; i < n_cp; i++) {
		free(DB.cp[i].ss_flags);
		free(DB.cp[i].name);
		free(DB.cp[i].p_em);
		free(DB.cp[i].xi_em);
		free(DB.cp[i].dguess);
		free(DB.cp[i].xeos);
		free(DB.cp[i].xeos_0);
		free(DB.cp[i].xeos_1);
		free(DB.cp[i].xeos_r);
		free(DB.cp[i].delta_mu);
		free(DB.cp[i].dfx);
		free(DB.cp[i].mu);
		free(DB.cp[i].gbase);
		free(DB.cp[i].ss_comp);
		free(DB.cp[i].ss_comp_mol);
		free(DB.cp[i].ss_comp_wt);
		free(DB.cp[i].sf);
	}

	int n_em_db = gv.n_em_db;
	for (i = 0; i < n_em_db; i++) {
		free(DB.EM_names[i]);
	}
	/*  ==================== SS_ref_db ==============================  */
	ndif 	= gv.n_Diff;
	n_Ppc  	= gv.n_Ppc;

	for (i = 0; i < gv.len_ss; i++) {
		// printf("SS being freed %s\n",gv.SS_list[i]);
		n_pc 	= gv.n_SS_PC[i];
		n_em 	= DB.SS_ref_db[i].n_em;
		n_sf 	= DB.SS_ref_db[i].n_sf;
		n_xeos 	= DB.SS_ref_db[i].n_xeos;

		NS_free(&DB.SS_ref_db[i]);

		if (DB.SS_ref_db[i].n_cat > 0){
			n_cat = DB.SS_ref_db[i].n_cat;
			for (j = 0; j < n_cat; j++) {	free(DB.SS_ref_db[i].C[j]);}	
			free(DB.SS_ref_db[i].C);
			for (j = 0; j < n_em; j++) {	free(DB.SS_ref_db[i].N[j]);}	
			free(DB.SS_ref_db[i].N);
			free(DB.SS_ref_db[i].Vec1);
			free(DB.SS_ref_db[i].Vec2);
		}

		free(DB.SS_ref_db[i].ss_flags);
		free(DB.SS_ref_db[i].solvus_id);

		free(DB.SS_ref_db[i].gbase);
		free(DB.SS_ref_db[i].gb_lvl);
		free(DB.SS_ref_db[i].z_em);
		free(DB.SS_ref_db[i].d_em);
		free(DB.SS_ref_db[i].density);
		free(DB.SS_ref_db[i].dguess);
		free(DB.SS_ref_db[i].iguess);
		free(DB.SS_ref_db[i].mguess);
		free(DB.SS_ref_db[i].idOrderVar);

		free(DB.SS_ref_db[i].p);
		free(DB.SS_ref_db[i].ElShearMod);
		free(DB.SS_ref_db[i].ElBulkMod);
		free(DB.SS_ref_db[i].ElCp);
		free(DB.SS_ref_db[i].ElExpansivity);
		free(DB.SS_ref_db[i].ape);
		free(DB.SS_ref_db[i].mat_phi);
		free(DB.SS_ref_db[i].mu_Gex);	
		free(DB.SS_ref_db[i].sf);
		free(DB.SS_ref_db[i].mu);
		free(DB.SS_ref_db[i].dfx);
		free(DB.SS_ref_db[i].ss_comp);
		free(DB.SS_ref_db[i].ElEntropy);
		free(DB.SS_ref_db[i].xi_em);
		free(DB.SS_ref_db[i].xeos);

		free(DB.SS_ref_db[i].ub);
		free(DB.SS_ref_db[i].lb);

		sym    = DB.SS_ref_db[i].symmetry;
		if (sym == 0){
			free(DB.SS_ref_db[i].W);
			free(DB.SS_ref_db[i].v);
		}
		else if (sym == 1){
			free(DB.SS_ref_db[i].W);
		}

		for (j = 0; j < ndif; j++) {	free(DB.SS_ref_db[i].mu_array[j]);}	free(DB.SS_ref_db[i].mu_array);
		if (DB.SS_ref_db[i].W_array != NULL){
			for (j = 0; j < ndif; j++) {	free(DB.SS_ref_db[i].W_array[j]);}	free(DB.SS_ref_db[i].W_array);
		}
		if (DB.SS_ref_db[i].v_array != NULL){
			for (j = 0; j < ndif; j++) {	free(DB.SS_ref_db[i].v_array[j]);}	free(DB.SS_ref_db[i].v_array);
		}

		free(DB.SS_ref_db[i].G_pc);
		free(DB.SS_ref_db[i].DF_pc);
		free(DB.SS_ref_db[i].tot_pc);
		free(DB.SS_ref_db[i].id_pc);
		free(DB.SS_ref_db[i].factor_pc);
		free(DB.SS_ref_db[i].info);

		n_em = DB.SS_ref_db[i].n_em;
		for (j = 0; j < n_pc; j++) {
			free(DB.SS_ref_db[i].p_pc[j]);
			// free(DB.SS_ref_db[i].mu_pc[j]);
			free(DB.SS_ref_db[i].comp_pc[j]);
			free(DB.SS_ref_db[i].xeos_pc[j]);			
		}
		free(DB.SS_ref_db[i].p_pc);
		// free(DB.SS_ref_db[i].mu_pc);
		free(DB.SS_ref_db[i].comp_pc);
		free(DB.SS_ref_db[i].xeos_pc);

		/** free Ppc */
		for (j = 0; j < n_em; j++){
			free(DB.SS_ref_db[i].EM_list[j]);
			free(DB.SS_ref_db[i].eye[j]);
			free(DB.SS_ref_db[i].Comp[j]);
			free(DB.SS_ref_db[i].dp_dx[j]);
		}
		free(DB.SS_ref_db[i].EM_list);
		free(DB.SS_ref_db[i].fName);
		free(DB.SS_ref_db[i].eye);
		free(DB.SS_ref_db[i].Comp);
		free(DB.SS_ref_db[i].dp_dx);

		if (strcmp(gv.SS_list[i], "DEW") == 0 || strcmp(gv.SS_list[i], "DEW_S24") == 0){
			for (j = 0; j < n_em; j++){ free(DB.SS_ref_db[i].mu_comp[j]); }
			free(DB.SS_ref_db[i].mu_comp);
		}

		for (j = 0; j < n_xeos; j++){ 
			free(DB.SS_ref_db[i].CV_list[j]);
			free(DB.SS_ref_db[i].bounds[j]);
			free(DB.SS_ref_db[i].bounds_ref[j]);
		}
		for (j = 0; j < n_sf; j++){ 
			free(DB.SS_ref_db[i].SF_list[j]);
		}
		free(DB.SS_ref_db[i].SF_list);
		free(DB.SS_ref_db[i].CV_list);
		free(DB.SS_ref_db[i].bounds);
		free(DB.SS_ref_db[i].bounds_ref);

		free(DB.SS_ref_db[i].G_Ppc);
		free(DB.SS_ref_db[i].DF_Ppc);
		free(DB.SS_ref_db[i].info_Ppc);

		for (j = 0; j < n_Ppc; j++) {
			free(DB.SS_ref_db[i].p_Ppc[j]);
			free(DB.SS_ref_db[i].mu_Ppc[j]);
			free(DB.SS_ref_db[i].comp_Ppc[j]);
			free(DB.SS_ref_db[i].xeos_Ppc[j]);			
		}
		free(DB.SS_ref_db[i].p_Ppc);
		free(DB.SS_ref_db[i].mu_Ppc);
		free(DB.SS_ref_db[i].comp_Ppc);
		free(DB.SS_ref_db[i].xeos_Ppc);
	}

	/*  ==================== GV ==============================  */
	/* Re-enabled 2026-07-19. Root cause of the earlier SIGABRT found: gv.buffer
	   was being repointed at Julia-GC-owned memory by MAGEMinApp's
	   refine_MAGEMin (AMR/MAGEMin_utils.jl, "gv[i].buffer = pointer(bufferType)")
	   instead of being written into in place - freeing that was an invalid
	   free on memory C never allocated. Fixed on the Julia side (now copies
	   bytes into gv.buffer's original malloc'd buffer instead of repointing
	   it), so gv.buffer stays a real, C-owned allocation for its whole
	   lifetime again, same as the other fields below. None of the other 9
	   fields are ever repointed like this anywhere in the Julia wrapper/app. */
	free(gv.outpath);
	free(gv.version);
	free(gv.File);
	free(gv.db);
	free(gv.sys_in);
	free(gv.buffer);
	free(gv.research_group);
	free(gv.arg_bulk);
	free(gv.arg_gamma);
	free(gv.mu_fix_idx);
	free(gv.mu_fix_val);
	free(gv.bulk_rock);

	n_ox 	= gv.len_ox;
	pp 		= gv.len_pp;
	ss 		= gv.len_ss;

	for (j = 0; j < n_ox; j++) {free(gv.ox[j]);} 		free(gv.ox);	
	for (j = 0; j < pp; j++) {	free(gv.PP_list[j]);} 	free(gv.PP_list);
	for (j = 0; j < ss; j++) {	free(gv.SS_list[j]);} 	free(gv.SS_list);
	for (j = 0; j < 2; j++) {	free(gv.pdev[j]);}		free(gv.pdev);
	for (j = 0; j < pp; j++) {	free(gv.pp_flags[j]);}	free(gv.pp_flags);
	for (j = 0; j < n_ox; j++) {free(gv.A[j]);}			free(gv.A);
	for (j = 0; j < n_ox; j++) {free(gv.A2[j]);}		free(gv.A2);

	free(gv.n_SS_PC);
	free(gv.act_PP);
	free(gv.n_min);
	free(gv.verifyPC);
	free(gv.n_ss_ph);
	free(gv.SS_PC_stp);

	free(gv.PGE_mass_norm);
	free(gv.Alg);
	free(gv.gamma_norm);
	free(gv.gibbs_ev);
	free(gv.ite_time);

	free(gv.V_cor);
	free(gv.dGamma);
	free(gv.gam_tot);
	free(gv.face_l);
	free(gv.gam_tot_0);
	free(gv.delta_gam_tot);
	free(gv.mass_residual);

	free(gv.ipiv);
	free(gv.work);
	free(gv.n_solvi);

	free(gv.pp_n);
	free(gv.pp_n_mol);
	free(gv.pp_n_wt);
	free(gv.pp_n_vol);
	free(gv.pp_xi);
	free(gv.delta_pp_n);
	free(gv.delta_pp_xi);

	free(gv.A_PGE);
	free(gv.fn_A);
	free(gv.fn_b);
	free(gv.fn_ipiv);
	fn_kkt_free(gv.fn_sys);
	free(gv.A0_PGE);
	free(gv.b_PGE);
	free(gv.cp_id);
	free(gv.pp_id);
	free(gv.dn_cp);
	free(gv.dn_pp);
	free(gv.b);
	free(gv.b1);
	free(gv.pc_id);
	free(gv.tmp1);
	free(gv.tmp2);
	free(gv.tmp3);
	free(gv.n_ss_array);
	/* ================ z_b ============= */
	for (j = 0; j < n_ox; j++) {free(z_b.elName[j]);} 		free(z_b.elName);	
	free(z_b.apo);
	free(z_b.masspo);
	free(z_b.opo);
	free(z_b.cpo);
	free(z_b.ElEntropy);
	free(z_b.id);
	free(z_b.bulk_rock);
	free(z_b.bulk_rock_cat);
	free(z_b.nzEl_array);
	free(z_b.zEl_array);

	/* ================ final free ============= */
	free(DB.EM_names);
	free(DB.PP_ref_db);
	free(DB.SS_ref_db);
	free(DB.sp);
	free(DB.cp);

	/* ================ simplex levelling ============= */
	destroy_simplex_A(splx_data);
	destroy_simplex_B(splx_data);
}

/** 
  This prints output on screen
**/
void PrintOutput(	global_variable 	gv,
					int 				rank,
					int 				l,
					Databases 			DB,
					double 				time_taken,
					bulk_info 			z_b				){
						
	int i;
	if (gv.verbose !=-1){
		printf(" Status             : %12i ",gv.status);
		if (gv.verbose == 1){PrintStatus(gv.status);}
		printf("\n");
		printf(" Mass residual      : %+12.5e\n",gv.BR_norm);
    	printf(" Rank               : %12i \n",rank);
    	printf(" Point              : %12i \n",l);
    	printf(" Temperature        : %+12.5f\t [C] \n",   z_b.T - 273.15);
		printf(" Pressure           : %+12.5f\t [kbar]\n", z_b.P);
       
 		if (gv.verbose == 1){
 			printf("\n______________________________\n");
			printf("| Comp. Time: %.6f (ms) |\n", time_taken*1000);
			printf("| Min.  Time: %.6f (ms) |", gv.tot_min_time);
            printf("\n══════════════════════════════\n");
        }
    }

	if (gv.verbose != -1){
		printf("\n");
		printf(" SOL = [G: %.3f] (%i iterations, %.2f ms)\n",gv.G_system,gv.global_ite,time_taken*1000.0);
		printf(" GAM = [");
		for (i = 0; i < z_b.nzEl_val - 1; i++){
			printf("%+8f,",gv.gam_tot[z_b.nzEl_array[i]]);
		}
		printf("%+8f",gv.gam_tot[z_b.nzEl_array[z_b.nzEl_val-1]]);
		printf("]\n\n");

		printf(" Phase : ");
		for (int i = 0; i < gv.len_cp; i++){
			if (DB.cp[i].ss_flags[1] == 1){
				printf(" %7s ", DB.cp[i].name);
			}
		}
		for (int i = 0; i < gv.len_pp; i++){
			if (gv.pp_flags[i][1] == 1){
				printf(" %7s ", gv.PP_list[i]);
			}
		}
		printf("\n");
		printf(" Mode  : ");
		for (int i = 0; i < gv.len_cp; i++){
			if (DB.cp[i].ss_flags[1] == 1){
				printf(" %.5f ", DB.cp[i].ss_n);
			}
		}
		for (int i = 0; i < gv.len_pp; i++){
			if (gv.pp_flags[i][1] == 1){
				printf(" %.5f ", gv.pp_n[i]);
			}
		}
		printf("\n");
	}
}

/** 
  This converts the solver status code to human-readable text and prints it to screen
**/
void PrintStatus( int status )
{
	if (status == 0){printf("\t [success]");}
	if (status == 1){printf("\t [success, under-relaxed]");}
	if (status == 2){printf("\t [success, heavily under-relaxed]");}
	if (status == 3){printf("\t [failure, reached maximum iterations]");}
	if (status == 4){printf("\t [failure, terminated due to slow convergence or divergence]");}
}
