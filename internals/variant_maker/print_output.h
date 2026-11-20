//
//  print_output.h
//  
//
//  Created by Eric Strobel on 8/29/24.
//

#ifndef print_output_h
#define print_output_h

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

#include "../global/global_defs.h"
#include "../global/global_structs.h"

#include "./variant_maker_defs.h"
#include "./variant_maker_structs.h"
#include "./vmt_indicators.h"
#include "./vmt_suffix.h"
#include "./make_barcodes.h"

#include "read_bcFile.h"

#define BC2_INDX_2_PRINT_INIT -1

/* print_output: print variants to output file */
void print_output(names * nm, basemap * bmap, int vTmpCnt, int varCnt, char * out_dir, int append_priming, int append_barcode, FILE * fp_brcd, int first_bc_2_use, int bcs_per_var, char * lnkr, int make_fasta, int lib_type);

/* print_reference_seq: print reference sequence to output file */
void print_reference_seq(FILE * out_fp, char * nm, char * seq, const char * type, int lib_type);

/* print_standard_variant: print variant sequence that does not contain a barcode */
void print_standard_variant(FILE * out_fp, FILE * fasta_fp, fasta * var, int crrnt_var, int append_priming, int lib_type, int make_vmt, int make_fasta);

/* print_barcoded_variant: print variant that contains barcode */
void print_barcoded_variant(FILE * out_fp, FILE * fasta_fp, FILE * link_fp, fasta * var, int crrnt_var, int append_priming, char * lnkr, int vTmpCnt, FILE * fp_brcd, int first_bc_2_use, int bcs_per_var, int make_fasta, int make_link, int lib_type);

/* mk_rndm_DNA_str: make DNA sequence composed of n random bases */
//NOTE: memory is allocated in function and needs to be freed elsewhere
void mk_rndm_DNA_str(char ** p_str, int n);

#endif /* print_output_h */
