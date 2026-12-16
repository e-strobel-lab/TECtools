//
//  map_unexpected_TDSPLY_reads.h
//  Files.xcfilescontainer
//
//  Created by Eric Strobel on 12/8/26.
//

#ifndef map_unexpected_TDSPLY_reads_h
#define map_unexpected_TDSPLY_reads_h

#include <stdio.h>
#include <stdlib.h>

#include "../../global/global_defs.h"
#include "../../global/global_structs.h"

#include "../../cotrans_preprocessor/cotrans_preprocessor_defs.h"

#include "../TECdisplay_mapper_defs.h"
#include "../TECdisplay_mapper_structs.h"

#include "../../utils/gen_utils.h"
#include "../../utils/io_management.h"
#include "../../utils/debug.h"
#include "../../seq_utils/isDNAbase.h"
#include "../../seq_utils/isIUPACbase.h"
#include "../../seq_utils/is_dgnrt_mtch.h"
#include "../../seq_utils/seq2bin_hash.h"
#include "../../seq_utils/seq2bin_long.h"
#include "../../seq_utils/revcomp.h"
#include "../../seq_utils/basemap.h"
#include "../../seq_utils/mapping_metrics.h"

#include "./UNV/call_fastp_TDSPLY.h"
#include "./UNV/set_anchor_pt.h"

/* unx_read_metrics: structure for tracking unexpected read processing metrics*/
typedef struct unx_read_metrics {
    int reads_processed;
    int uniq_seqs;
    int too_short;
    int * fltr_uniq;
    int * fltr_tot;
} unx_read_metrics;

/* prcs_unexpectd_TDSPLY_reads: coordinates targets parsing, fastp processing, read mapping, and output file gen */
int prcs_unexpected_TDSPLY_reads(TDSPLY_names * nm, char * minQ, fastp_params fastp_prms, int trim_tail, int cutoff);

/* parse_filter: parse filter file and store filters in TDSPLY_filter struct */
//TODO: consider checking for filter redundancy?
int parse_filter(TDSPLY_names * nm, TDSPLY_filter ** fltr);

/* map_unexpected_TDSPLY_reads: determine number of occurrences of variant sequences */
void map_unexpected_TDSPLY_reads(FILE *ifp, compact_h_node **htbl, compact_h_node_bank * chn_bank, compact_target_bank * ctrg_bank, int trim_tail, unx_read_metrics * met);

/* trim_read_tail: trim bases from merged read tail. used to remove randomized bases from
the head of read 1, which is the tail of the reverse-complement of the merged read */
void trim_read_tail(char * read, int trim_tail, unx_read_metrics * met);

/* print_UNX_output: print output files from unexpected read mapping */
void print_UNX_output(compact_target * ctrg, int ctrg_cnt, TDSPLY_filter * fltr, int fltr_cnt, char * out_nm, int cutoff, unx_read_metrics * met);

/* test_filter: test whether read sequence is concordant with a filter sequence
 that contains degenerate bases */
int test_filter(char * seq, char * fltr);

/* cmpfunc: simple int comparison function used to sort ctrg array. */
int cmpfnc(const void * a, const void * b);

/* print_UNX_metrix: print unexpected read processing metrics file */
void print_UNX_metrics(unx_read_metrics * met, TDSPLY_filter * fltr, int fltr_cnt);

#endif /* map_unexpected_TDSPLY_reads_h */
