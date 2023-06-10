#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <getopt.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif
#include "test_vbatch.h"
#ifdef USE_MAGMA
#include "cuda.h"
#include "magma_v2.h"
#endif

/*
 ---------------------------------------
 simple program to test vbatch
 ---------------------------------------
*/

int main(int argc, char *argv[])
{

#if defined(USE_COMPLEX_Z)      
	typedef std::complex<double> MYTYPE;
#else
	typedef double MYTYPE;
#endif

	const SizeType ialign = 32;
	const SizeType idebug = 1;
	SizeType noperator = 2;
	SizeType left_size = 8;
	SizeType max_keep_states = 2000;

	const double giga = 1000.0*1000.0*1000.0;

	size_t nbytes_X = 0;
	size_t nbytes_Y = 0;


	/*
  -----------------------------------------------------------
  ./test_vbatch -o noperator -n left_sites -m max_keep_states
  -----------------------------------------------------------
  */
#ifdef USE_MAGMA
	const char *getopt_string = "g:o:n:m:";
# else
	const char *getopt_string = "o:n:m:";
#endif

	int opt = 0;
	while ((opt = getopt(argc,argv,getopt_string)) != -1) {
		switch(opt) {
		case 'n':
			left_size = atoi(optarg);
			break;
		case 'o':
			noperator = atoi(optarg);
			break;
		case 'm':
			max_keep_states = atoi(optarg);
			break;
#ifdef USE_MAGMA
		case 'g':
		{
			SizeType max_gpus = atoi( optarg );
			if (max_gpus <= 0) {  max_gpus = 1; };
			printf("calling dmrg_set_max_gpus(%d)\n",max_gpus);
			dmrg_set_max_gpus( max_gpus );
			break;
		}
#endif
		default: /* '?' */
#ifdef USE_MAGMA
			fprintf(stderr,"Usage: %s [-g max_gpus] [-o noperator] [-n left_size] [-m max_states]\n",
			        argv[0] );
#else
			fprintf(stderr,"Usage: %s [-o noperator] [-n left_size] [-m max_states]\n",
			        argv[0] );
#endif
			exit( EXIT_FAILURE );
		};
	};

	dmrg_init( );

	SizeType right_size = left_size;
	SizeType target_up = (left_size+right_size)/2;
	SizeType target_down = target_up;
	SizeType max_patches = (1 + target_up)*(1+target_down);
	/*
 ---------------------------
 assume left part is growing
 ---------------------------
*/
	const SizeType keep_left_states = 4*max_keep_states;
	const SizeType keep_right_states = max_keep_states;

	const SizeType max_patches_dim = ialign * ICEIL( max_patches+1, ialign);

	fprintf(stderr,"max_patches_dim=%lu\n", max_patches_dim);

	VectorSizeType left_patch_size_(max_patches_dim,0);
	VectorSizeType left_patch_up_(max_patches_dim,0);
	VectorSizeType left_patch_down_(max_patches_dim,0);

	VectorSizeType right_patch_size_(max_patches_dim,0);
	VectorSizeType right_patch_up_(max_patches_dim,0);
	VectorSizeType right_patch_down_(max_patches_dim,0);

	{
		SizeType nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel
#pragma omp master
		{ nthreads =  omp_get_num_threads(); }
#endif
		printf("using %lu threads\n", nthreads );
	}

	SizeType npatches = gen_patches_comb(
	            left_size,
	            right_size,
	            target_up,
	            target_down,
	            keep_left_states,
	            keep_right_states,
	            left_patch_size_, // Fill
	            right_patch_size_, // Fill
	            left_patch_up_, // Fill
	            left_patch_down_, // Fill
	            right_patch_up_, // Fill
	            right_patch_down_ // Fill
	            );

	/*
 ---------------------------
 estimate length of X vector
 ---------------------------
 */
	SizeType xy_size = 0;
	{
		SizeType ipatch = 0;
		for(ipatch=1; ipatch <= npatches; ipatch++) {
			SizeType nrowX = right_patch_size_[ipatch-1];
			SizeType ncolX = left_patch_size_[ipatch-1];
			xy_size += (nrowX * ncolX );
		};
	}

	printf("left_size=%lu, right_size=%lu, target_up=%lu, target_down=%lu\n",
	       left_size,    right_size,    target_up,    target_down );
	printf("keep_left_states=%lu, keep_right_states=%lu, noperator=%lu, xy_size=%lu\n",
	       keep_left_states,    keep_right_states, noperator,  xy_size );
	printf("npatches=%lu\n", npatches );

	if (idebug >= 1) {
		SizeType ipatch=0;
		for(ipatch=1; ipatch  <= npatches; ipatch++) {
			printf("ipatch=%lu, left_patch_size=%lu, right_patch_size=%lu\n",
			       ipatch, left_patch_size_[ipatch-1], right_patch_size_[ipatch-1] );
		};
		fflush(stdout);
	}




	std::vector<MYTYPE> Abatch_;
	std::vector<MYTYPE> Bbatch_;

	std::vector<MYTYPE* > pAbatch_(npatches,nullptr); //
	std::vector<MYTYPE* > pBbatch_(npatches,nullptr); //  Destroy pointers later

	VectorIntegerType ld_gAbatch_(npatches+1,0);
	VectorIntegerType ld_gBbatch_(npatches+1,0);

	VectorSizeType left_patch_start_(npatches+1,0);
	VectorSizeType right_patch_start_(npatches+1,0);
	VectorSizeType xy_patch_start_(npatches+1,0);
	VectorSizeType nC_(npatches*npatches,0);

	SizeType ld_Abatch = 0;
	SizeType ld_Bbatch = 0;

	std::vector<MYTYPE* > Amatrix(npatches*npatches*noperator,nullptr);
	std::vector<MYTYPE* > Bmatrix(npatches*npatches*noperator,nullptr); // Destroy pointers later

	VectorSizeType ld_Amatrix(npatches*npatches*noperator,0);
	VectorSizeType ld_Bmatrix(npatches*npatches*noperator,0);

	setup_matrix<MYTYPE>(noperator,
	                     npatches,
	                     left_patch_size_,
	                     Amatrix, // Fill
	                     ld_Amatrix); // Fill

	setup_matrix<MYTYPE>( noperator,
	                      npatches,
	                      right_patch_size_,
	                      Bmatrix, // Fill
	                      ld_Bmatrix); // Fill

	const SizeType use_sparse = (1 == 1);

	if (use_sparse) {
		setup_sparse_batch<MYTYPE>( noperator,
		                            npatches,
		                            left_patch_size_,
		                            right_patch_size_,
		                            Amatrix,
		                            ld_Amatrix,
		                            Bmatrix,
		                            ld_Bmatrix,
		                            left_patch_start_,  // Fill
		                            right_patch_start_, // Fill
		                            xy_patch_start_,  // Fill
		                            nC_, // Fill
		                            pAbatch_, // Fill
		                            ld_gAbatch_, // Fill
		                            pBbatch_,  // Fill
		                            ld_gBbatch_); // Fill
	}
	else {

		SizeType i = 0;
		for(i=0; i < npatches*npatches; i++) {
			nC_[i] = noperator;
		};


		setup_vbatch<MYTYPE>( noperator,
		                      npatches,
		                      left_patch_size_,
		                      right_patch_size_,
		                      left_patch_start_, // Fill
		                      right_patch_start_, // Fill
		                      xy_patch_start_, // Fill
		                      Abatch_, // Fill
		                      ld_Abatch, // Fill
		                      Bbatch_, // Fill
		                      ld_Bbatch, // Fill
		                      Amatrix,
		                      ld_Amatrix,
		                      Bmatrix,
		                      ld_Bmatrix);
	};


	double total_gflops = 0;
	{
		double gmemA = 0;
		double gmemB = 0;
		double gmemBX = 0;
		double gmemXY = 0;

		estimate_work( npatches,
		               left_patch_size_,
		               right_patch_size_,
		               nC_,
		               &total_gflops,
		               &gmemA,
		               &gmemB,
		               &gmemBX,
		               &gmemXY
		               );

		double gmemA_gbytes = gmemA * sizeof(MYTYPE)/giga;
		double gmemB_gbytes = gmemB * sizeof(MYTYPE)/giga;
		double gmemBX_gbytes = gmemBX * sizeof(MYTYPE)/giga;
		double gmemXY_gbytes = gmemXY * sizeof(MYTYPE)/giga;


		printf("total_gflops=%lf \n", total_gflops );
		printf("test_vbatch:estimated memory for Amat=%lf GBytes\n", gmemA_gbytes );
		printf("test_vbatch:estimated memory for Bmat=%lf GBytes\n", gmemB_gbytes );
		printf("test_vbatch:estimated memory for BXmat=%lf GBytes\n", gmemBX_gbytes );
		printf("test_vbatch:estimated memory for X and Y =%lf GBytes\n", gmemXY_gbytes );

		SizeType total_memory_in_nbytes = 0;
		get_total_memory<MYTYPE>( noperator,
		                          npatches,
		                          Amatrix,
		                          ld_Amatrix,
		                          Bmatrix,
		                          ld_Bmatrix,
		                          left_patch_size_,
		                          right_patch_size_,
		                          total_memory_in_nbytes);
		printf("total_memory_in_nbytes = %lf GBytes\n",
		       (double) total_memory_in_nbytes/giga );


	}



	SizeType xy_size_dim = ialign * ICEIL( xy_size, ialign );


	// nbytes_X = ( sizeof(T) * xy_size_dim );
	MYTYPE* X_  = new MYTYPE[xy_size_dim];
	assert( X_ != NULL );

	// nbytes_Y = ( sizeof(T) * xy_size_dim );
	MYTYPE* Y_  = new MYTYPE[xy_size_dim];
	assert( Y_ != NULL );


	// std::vector<MYTYPE> X_(xy_size_dim,MYTYPE(0));
	// std::vector<MYTYPE> Y_(xy_size_dim,MYTYPE(0));

	{
#ifdef USE_SETVECTOR
		std::vector<MYTYPE> hX_(xy_size_dim,MYTYPE(0));
#else
		MYTYPE* hX_ = X_;
#endif

		SizeType i = 0;
		for(i=1; i <= xy_size; i++) {
			hX_[i-1] = ((MYTYPE) i )/( (MYTYPE) xy_size );
		};

#ifdef USE_GETSET
		{
			const SizeType incx = 1;
			const SizeType incy = 1;
			dmrg_Xsetvector<MYTYPE>( xy_size,
			                         &(hX_[0]), incx,
			        X_, incy );
		};
#endif



	};


	{
		SizeType itimes = 0;
		const SizeType ntimes = 3;

		double total_time = -dmrg_get_wtime();
		for(itimes=1; itimes <= ntimes; itimes++) {
			double ttime = -dmrg_get_wtime();
			if (use_sparse) {
				apply_Htarget_sparse<MYTYPE>( noperator,
				                              npatches,
				                              left_patch_start_,
				                              right_patch_start_,
				                              xy_patch_start_,
				                              nC_,
				                              pAbatch_,
				                              ld_gAbatch_,
				                              pBbatch_,
				                              ld_gBbatch_,
				                              X_,
				                              Y_ );


			}
			else {
				/*
	 apply_Htarget_vbatch( noperator,npatches,
					   left_patch_start_, right_patch_start_, xy_patch_start_,
					   Abatch_, ld_Abatch, Bbatch_,  ld_Bbatch, X_, Y_ );
	*/
			};
			ttime += dmrg_get_wtime();
			printf("itimes=%lu, time=%lf sec, gflops/sec=%lf\n",
			       itimes,    ttime,       total_gflops/ttime );
		};
		total_time += dmrg_get_wtime();
		printf("total_time = %lf sec, ntimes = %lu, averaged gflops = %lf\n",
		       total_time,   ntimes,  ntimes * total_gflops / total_time );
		printf("test_vbatch: memory X (%f GBytes) Y (%f GBytes)\n",
		       (double) nbytes_X / (giga),
		       (double) nbytes_Y / (giga) );
	}

#ifdef USE_GETSET
	std::vector<MYTYPE> hY_(xy_size_dim,MYTYPE(0));
	{
		const SizeType incx = 1;
		const SizeType incy = 1;
		dmrg_Xgetvector<MYTYPE>( xy_size,
		                         Y_,  incx,
		                         &(hY_[0]), incy );
	};
#else
	MYTYPE* hY_ = Y_;
#endif

	/*
  * ---------------------------------
  * generate summary statistics for Y
  * ---------------------------------
  */
	{
		SizeType i = 0;
		MYTYPE Y_avg = 0;
		double Y_max = ABS(hY_[0]);
		double Y_min = ABS(hY_[0]);

		for(i=1; i <= xy_size; i++) {
			Y_avg += hY_[0];
			Y_max = (ABS(hY_[i-1]) > Y_max) ? ABS(hY_[i-1]) : Y_max;
			Y_min = (ABS(hY_[i-1]) < Y_min) ? ABS(hY_[i-1]) : Y_min;
		};
		Y_avg = Y_avg/( (double) xy_size );
		printf("ABS(Y_avg) = %le, Y_max = %le Y_min = %le \n",
		       (double) ABS(Y_avg), Y_max, Y_min );
	};

	dmrg_finalize();

	delete[] X_;
	delete[] Y_;
#ifdef USE_MAGMA
	magma_finalize();
#endif

	exit(0);
	return(0);
}

