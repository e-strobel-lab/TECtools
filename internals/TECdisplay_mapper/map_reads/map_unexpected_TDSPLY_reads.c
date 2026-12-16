//
//  map_unexpected_TDSPLY_reads.c
//  Files.xcfilescontainer
//
//  Created by Eric Strobel on 12/8/26.
//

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

#include "map_unexpected_TDSPLY_reads.h"

/* prcs_unexpectd_TDSPLY_reads: coordinates targets parsing, fastp processing, read mapping, and output file gen */
int prcs_unexpected_TDSPLY_reads(TDSPLY_names * nm, char * minQ, fastp_params fastp_prms, int trim_tail, int cutoff)
{
    printf("processing unexpected TECdisplay_reads...\n");
    
    FILE * ifp = NULL;     //pointers for merged fastq file
    FILE * fp_trgs = NULL; //pointer for targets file
    
    int i = 0; //general purpose index
    int j = 0; //general purpose index
    
    unx_read_metrics met = {0}; //structure for tracking unexpected read processing metrics
    
    int ret = 0; //variable for storing snprintf return value
    
    /**** parse provided filters and allocate mem for tracking filter metrics ****/
    int fltr_cnt = 0;           //number of filters
    TDSPLY_filter * fltr = {0}; //structure for storing filters
    
    if (nm->fltr[0]) {                      //if a filter file was provided
        fltr_cnt = parse_filter(nm, &fltr); //parse the filter file
        
        //allocate memory for tracking unique matches to each filter
        if ((met.fltr_uniq = calloc(fltr_cnt+1, sizeof(*met.fltr_uniq))) == NULL) {
            printf("prcs_unexpected_TDSPLY_reads: error - failed to allocate memory for uniq sequences per filter tracking metrics. aborting...\n");
            abort();
        }
        
        //allocate memory for tracking total matches to each filter
        if ((met.fltr_tot = calloc(fltr_cnt+1, sizeof(*met.fltr_tot))) == NULL) {
            printf("prcs_unexpected_TDSPLY_reads: error - failed to allocate memory for total reads per filter tracking metrics. aborting...\n");
            abort();
        }
    } else {
        printf("print_UNX_output: error - no filter detected. aborting...\n");
        abort();
    }
    /** end ofparse provided filters and allocate mem for tracking filter metrics **/
        
    /********** allocate compact target and hash table memory ***********/
    compact_target_bank ctrg_bank = {NULL, NULL, 0};   //pointer for array of hash table compact targets
    ctrg_bank.count = 0;                               //initialize compact target count to 0
    compact_target_bank *crrnt_ctrg_bank = &ctrg_bank; //pointer for handling compact target bank
    
    compact_h_node **chtbl = NULL;                     //compact target hash table root
    compact_h_node_bank chn_bank = {NULL, NULL, 0};    //bank for compact target hash table nodes
    chn_bank.count = 0;                                //initialize compact hash table node count to zero
    compact_h_node_bank *crrnt_chn_bank = &chn_bank;   //pointer for handling hash node bank
       
    //allocate BLOCK_SIZE compact targets within root ctrg bank
    if ((ctrg_bank.ctrg = calloc(BLOCK_SIZE, sizeof(*ctrg_bank.ctrg))) == NULL) {
        printf("prcs_unexpected_TDSPLY_reads: error - compact target memory allocation failed. aborting...\n");
        abort();
    }
    
    //allocate TABLE_SIZE hash table node pointers
    if ((chtbl = calloc(TABLE_SIZE, sizeof(*chtbl))) == NULL) {
        printf("prcs_unexpected_TDSPLY_reads: error - hash table memory allocation failed. aborting...\n");
        abort();
    }
    
    //allocate BLOCK_SIZE hash table nodes
    if ((chn_bank.chn = calloc(BLOCK_SIZE, sizeof(*chn_bank.chn))) == NULL) {
        printf("prcs_unexpected_TDSPLY_reads: error - hash table node memory allocation failed. aborting...\n");
        abort();
    }
    /******* end of compact target and hash table memory allocation *******/
    
    /***************** obtain sample name prefix *******************/
    get_sample_name(nm->file[READ1], nm->smpl[READ1]); //get read 1 sample name
    get_sample_name(nm->file[READ2], nm->smpl[READ2]); //get read 2 sample name
    ret = snprintf(nm->mrg, MAX_LINE+1, "%s_merged", nm->smpl[READ1]);    //construct merged read sample name
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("prcs_unexpected_TDSPLY_reads: error - error when constructing output file name. aborting...\n");
        abort();
    }
    /*************** end of obtain sample name prefix ****************/
    
    /************* process sequencing reads **************/
    
    mk_out_dir("processed");           //make directory for output files
    call_fastp_TDSPLY(nm, fastp_prms); //fastp pre-processing todo pass by reference?
    
    char processed_file[MAX_LINE+1]; //array for storing fastp-processed file path
    char gunzip[MAX_LINE+1];         //array for storing gunzip command
    
    //construct fastp-processed file path
    ret = snprintf(processed_file, MAX_LINE+1, "./processed/%s.fq", nm->mrg);
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("prcs_unexpected_TDSPLY_reads: error - error when constructing fastp-processed file path. aborting...\n");
        abort();
    }
    
    //construct gunzip command
    ret = snprintf(gunzip, MAX_LINE+1, "gunzip %s", processed_file);
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("prcs_unexpected_TDSPLY_reads: error - error when constructing gunzip command. aborting...\n");
        abort();
    }
    
    system(gunzip); //gunzip merged reads file
    
    //open merged read file
    if ((ifp = fopen(processed_file, "r")) == NULL) { //open merged reads file
        printf("prcs_unexpected_TDSPLY_reads: error - could not open %s as merged read file. Aborting program...\n", processed_file);
        abort();
    }
    
    //map reads
    map_unexpected_TDSPLY_reads(ifp, chtbl, crrnt_chn_bank, crrnt_ctrg_bank, trim_tail, &met);
    
    //allocate memory for a contiguous array of pointers to compact_target structures for sorting
    compact_target * ctrg = NULL;
    if ((ctrg = calloc(met.uniq_seqs, sizeof(*ctrg))) == NULL) {
        printf("prcs_unexpected_TDSPLY_reads: error - failed to allocate compact_target pointers for sorting. aborting...\n");
        abort();
    }
    
    //set pointers to all compact_target structures that were assigned sequences during unexpected read mapping
    i = 0;                        //initialize compact_target index i to 0
    crrnt_ctrg_bank = &ctrg_bank; //point crrnt_ctrg_bank to root compact_target_bank
    int prev_ctrg_bank_cnt = 0;
    
    while (crrnt_ctrg_bank != NULL) { //until the end of the compact_target_bank linked list is reached
        
        //point ctrg pointers to compact_target structures associated with the current compact_target_bank
        for (j = 0; j < crrnt_ctrg_bank->count && i < met.uniq_seqs; j++) {
            ctrg[i++] = crrnt_ctrg_bank->ctrg[j];
        }
        prev_ctrg_bank_cnt = crrnt_ctrg_bank->count; //set count of current bank before setting next bank
        crrnt_ctrg_bank = crrnt_ctrg_bank->nxt;      //point crrnt_ctrg_bank to the next compact_target_bank
    }
    
    //throw error if:
    //  - the number of ctrg pointers set (i) does not match the number of unique sequences detected
    //  - the number of ctrgs assigned when processing the last bank does not match the expected count
    //  - the pointer to the next compact_target_bank in the linked list is not NULL
    if (i != met.uniq_seqs || j != prev_ctrg_bank_cnt || crrnt_ctrg_bank != NULL) {
        printf("prcs_unexpected_TDSPLY_reads: error - error occurred when setting compact_target pointers for sorting. aborting...\n");
        abort();
    }
    
    //sort ctrg pointer array
    qsort(&ctrg[0], met.uniq_seqs, sizeof(ctrg[0]), cmpfnc);
    
    //close merged read file
    if ((fclose(ifp)) == EOF) {
        printf("prcs_unexpected_TDSPLY_reads: error - error occurred when closing merged read file. aborting...\n");
        abort();
    }
    
    print_UNX_output(ctrg, met.uniq_seqs, fltr, fltr_cnt, nm->out_nm, cutoff, &met); //print output file
    /********** end of process sequencing reads **********/
    
    /************ print metrics and clean up *************/
    print_UNX_metrics(&met, fltr, fltr_cnt);                     //print read processing/mapping metrics
    
    //compress merged fastq file
    char gzip[MAX_LINE+1]; //array to store gzip command
    
    ret = snprintf(gzip, MAX_LINE+1, "gzip %s", processed_file); //construct gzip command
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("prcs_unexpected_TDSPLY_reads: error - error when constructing gzip command. aborting...\n");
        abort();
    }
    system(gzip); //gzip merged read file
    /*********** end of print metrics clean up ***********/
        
    return 1;
}

/* parse_filter: parse filter file and store filters in TDSPLY_filter struct */
//TODO: consider checking for filter redundancy?
int parse_filter(TDSPLY_names * nm, TDSPLY_filter ** fltr)
{
    char line[MAX_LINE+1] = {0}; //array for line storage
    char * p_nm = NULL;          //pointer to filter name
    char * p_sq = NULL;          //pointer to filter sequence
    
    int fltr_cnt = 0; //the number of filters
    
    FILE * fltr_fp = NULL; //pointer to filter file
    
    //determine number of filters
    if ((fltr_fp = fopen(nm->fltr, "r")) == NULL) { //open filter file
        printf("parse_filter: error - failed to open filter file. aborting...\n");
        abort();
    }
    
    for (fltr_cnt = 0; get_line(line, fltr_fp); fltr_cnt++) {;} //count number of lines in filter file
    
    if (fclose(fltr_fp) == EOF) { //close filter file
        printf("parse_filter: error - failed to close filter file. aborting...\n");
        abort();
    }
    line[0] = '\0'; //reset line[0] to null terminator
    
    //allocate memory for filters
    if ((*fltr = calloc(fltr_cnt, sizeof(**fltr))) == NULL) {
        printf("parse_filter: error - failed to allocate memory for filters. aborting...\n");
        abort();
    }
    
    //store filters
    if ((fltr_fp = fopen(nm->fltr, "r")) == NULL) { //open filter file
        printf("parse_filter: error - failed to open filter file. aborting...\n");
        abort();
    }
    
    int i = 0; //general purpose index
    int j = 0; //general purpose index
    int k = 0; //general purpose index
    
    for (i = 0; i < fltr_cnt; i++) { //for each filter
        get_line(line, fltr_fp);     //get the next line from the filter file
        for (j = 0; line[j] != '\t' && line[j]; j++) {}; //iterate to first tab
        
        if (j > 0 && line[j] == '\t' && line[j+1]) { //if tab is preceded and succeeded by a character
            
            line[j] = '\0';    //set tab to term null
            p_nm = &line[0];   //point p_nm to index 0
            p_sq = &line[j+1]; //point p_sq to the index after the tab
            
            for (k = 0; p_sq[k]; k++) { //test whether the filter sequence is composed of IUPAC bases
                if (!isIUPACbase(p_sq[k])) {
                    printf("parse_filter: error - detected non-IUPAC base character '%c' (ASCII: %d) in filter sequence. aborting...\n", p_sq[k], p_sq[k]);
                    abort();
                }
            }
            
            //allocate memory for the filter name
            if (((*fltr)[i].nm = malloc((strlen(p_nm)+1) * sizeof(*((*fltr)[i].nm)))) == NULL) {
                printf("parse_filter: error - failed to allocate storage for filter name. aborting...\n");
                abort();
            }
            
            //allocate memory for the filter sequence
            if (((*fltr)[i].sq = malloc((strlen(p_sq)+1) * sizeof(*((*fltr)[i].sq)))) == NULL) {
                printf("parse_filter: error - failed to allocate storage for filter sequence. aborting...\n");
                abort();
            }
            
            strcpy((*fltr)[i].nm, p_nm); //store the filter name
            strcpy((*fltr)[i].sq, p_sq); //store the filter sequence
            
        } else {
            printf("parse_filter: error - unexpected format for filter file line. aborting...\n");
            abort();
        }

        line[0] = '\0'; //reset line[0] to null terminator
        p_nm = NULL;    //reset p_nm to NULL
        p_sq = NULL;    //reset p_sq to NULL
    }
    
    //close the filter file
    if (fclose(fltr_fp) == EOF) {
        printf("parse_filter: error - failed to close filter file. aborting...\n");
        abort();
    }
    
    return fltr_cnt; //return the number of filters that were parsed
}

/* map_unexpected_TDSPLY_reads: determine number of occurrences of variant sequences */
void map_unexpected_TDSPLY_reads(FILE *ifp, compact_h_node **htbl, compact_h_node_bank * chn_bank, compact_target_bank * ctrg_bank, int trim_tail, unx_read_metrics * met)
{
    extern int debug;  //flag to turn on debug mode
        
    //general variables
    int i = 0;       //general purpose index
    int j = 0;       //general purpose index
    int proceed = 1; //flag to indicate that read processing should proceed
    
    //read variables
    char read[FQ_LINES][MAX_LINE+1] = {{0}}; //array for storing all four lines of fastq entry
    char read_rc[MAX_LINE+1] = {0};          //array for storing reverse complement of read
    char qscore_rev[MAX_LINE+1] = {0};       //array for storing reversed qscore string
    
    //mapping variables
    char * anchor_pt = NULL; //pointer to the location of the anchor sequence
    char * end5p = NULL;     //pointer to 5' end of the RNA target sequence
    char * qscore5p = NULL;  //pointer to qscores starting at 5' end of native sequence
        
    compact_h_node **p_rdnd = NULL; //pointer for compact_h_node handling
    compact_target *p_ctrg = NULL;  //pointer for compact_target handling
    
    binary_seq bin_seq = {0}; //structure for storing binary-encoded read sequence
    uint64_t hash = 0;        //hash key
    
    for (i = 0, proceed = 1; proceed; i++) {
        
        /*** zero critical values before each loop iteration ***/
        for (j = 0; j < FQ_LINES; j++) { //initialize fastq arrays to 0
            read[j][0] = '\0';
        }
        
        read_rc[0] = '\0';    //initialize read revcomp array to 0
        qscore_rev[0] = '\0'; //initialize qscore reverse array to 0
        
        anchor_pt = NULL;     //initialize anchor point pointer to NULL
        end5p = NULL;         //initialize 5' end pointer to NULL
        qscore5p = NULL;      //initialize qscore5p pointer to NULL
        
        p_rdnd = NULL;        //initialize hash table node pointer to NULL
        p_ctrg = NULL;        //initialize compact_target pointer to NULL
        
        free(bin_seq.sq);     //free binary-encoded sequence memory
        bin_seq.sq = NULL;    //initialize binary-encoded sequence pointer to NULL
        bin_seq.ln = 0;       //initialize bin_seq len to NULL
        bin_seq.mx = 0;       //initialize bin_seq max to NULL
        bin_seq.nn = 0;       //initialize bin_seq non-native to NULL
        
        hash = 0;             //initialize hash value to 0
        
        /* copy fastq file lines to read array */
        for (j = 0; j < FQ_LINES && proceed; j++) {
            if (!get_line(&read[j][0], ifp)) { //get merged read fastq line, test success of get_line
                //test failed. this should only occur at end of file and get_line will
                //throw an error if an unexpected input line is encountered
                proceed = 0;
            }
        }
        
        /* map read */
        if (proceed) {
            met->reads_processed++; //track total number of reads processed
            
            /* reverse complement read and reverse qscore */
            //mapping is done with the reverse complement of the read. although revcomping slows
            //down the analysis, it is much simpler to identify the anchor point and generate
            //a hash key using the reverse complement of the read, which is the sense orientation
            //of the sequence.
            reverse_complement(read_rc, read[LINE2], REVCOMP);
            reverse_complement(qscore_rev, read[LINE4], REVERSE);
            trim_read_tail(read_rc, trim_tail, met);
            
            
            /* map the anchor point and set the 5' end of the target RNA */
            //search for anchor point and, if found, set pointers to 5' end start
            //of the read (end5p) and quality score (qscore5p) strings
            //TODO: when necessary, can make anchor type a user-specified option
            if ((anchor_pt = set_anchor_pt(read_rc, qscore_rev, &end5p, &qscore5p, SC1_ANCHOR)) != NULL) { //set anchor
                
                seq2bin_long(end5p, &bin_seq, MAX_BLOCKS);
                hash = hash_long_bsq(&bin_seq);
                p_rdnd = srch_ctrg_htbl(&bin_seq, hash, htbl, 0);
                
                if ((*p_rdnd) == NULL) {                           //no existing hash table node for target sequence
                    (*p_rdnd) = &chn_bank->chn[chn_bank->count++]; //assign node from hash node bank
                    if (chn_bank->count >= BLOCK_SIZE) {           //check that bank was not filled
                        extend_ch_bank(&chn_bank);                 //extend bank if needed
                    }
                    
                    p_ctrg = &ctrg_bank->ctrg[ctrg_bank->count++]; //set pointer to next ctrg structure in bank
                    copy_binary_seq(&p_ctrg->bsq, &bin_seq);       //copy bin seq of current read to ctrg struct
                    p_ctrg->cnt++;                                 //increment count for first identified seq
                    if (ctrg_bank->count >= BLOCK_SIZE) {          //check that bank was not filled
                        extend_ctrg_bank(&ctrg_bank);              //extend bank if needed
                    }
                    
                    (*p_rdnd)->ctrg = p_ctrg; //set node to point to current target
                    met->uniq_seqs++;         //increment new_node counter
                    
                } else {
                    (*p_rdnd)->ctrg->cnt++; //increment count
                }
            }
            
            //track ongoing processing.
            if (i % 100000 == 0) {
                putchar('>');
                fflush(stdout);
            }
        }
    }
    
    printf("\n\n"); //print newlines after processing tracking '>' chars
    
    return;
}

/* trim_read_tail: trim bases from merged read tail. used to remove randomized bases from
the head of read 1, which is the tail of the reverse-complement of the merged read */
void trim_read_tail(char * read, int trim_tail, unx_read_metrics * met)
{
    int len = strlen(read); //set len to the length of the read
    
    if (len > trim_tail) {            //if the trim_tail length does not exceed the read length
        read[len - trim_tail] = '\0'; //trim the read tail by trim_tail bases
    } else {                          //otherwise
        met->too_short++;             //track number of too short reads
    }
    
    return;
}

/* cmpfunc: simple int comparison function used to sort ctrg array. */
int cmpfnc(const void * a, const void * b)
{
    compact_target * ctrg_a = (compact_target *)a;
    compact_target * ctrg_b = (compact_target *)b;
    
    int cnt_a = ctrg_a->cnt;
    int cnt_b = ctrg_b->cnt;
    
    return (cnt_a < cnt_b) - (cnt_a > cnt_b);
}

/* print_UNX_output: print output files from unexpected read mapping */
void print_UNX_output(compact_target * ctrg, int ctrg_cnt, TDSPLY_filter * fltr, int fltr_cnt, char * out_nm, int cutoff, unx_read_metrics * met)
{
    int i = 0;   //general purpose index
    int j = 0;   //general purpose index
    int k = 0;   //general purpose index
    int ret = 0; //snprintf return value
        
    char all_dir[16]   = {"00_all_variants"};      //all variant directory name
    char fltrd_dir[21] = {"01_filtered_variants"}; //filtered variant directory name
    
    mk_out_dir(all_dir);   //make directory for all variant output file
    mk_out_dir(fltrd_dir); //make_directory for filtered variant output file
    
    //generate all variant output file
    FILE * all_ofp = NULL;             //all variant output file pointer
    char all_ofp_nm[MAX_LINE+1] = {0}; //array for generating all variant output file name
    
    ret = snprintf(all_ofp_nm, MAX_LINE+1, "%s/%s_all_vars.txt", all_dir, out_nm); //generate file name
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("print_UNX_output: error - failed to generate all variant output file name. aborting...\n");
        abort();
    }
    
    if ((all_ofp = fopen(all_ofp_nm, "w")) == NULL) { //generate all variant output file
        printf("print_UNX_output: error - failed to generate all variant output file. aborting...\n");
        abort();
    }
    
    //generate filtered variant output files
    FILE ** fltr_ofp = NULL;                     //pointer for allocating filtered variant output file pointers
    char fltr_ofp_nm[MAX_LINE+1] = {0};          //array for generating filtered variant output file names
    char * p_nm = NULL;                          //name to use for filtered variant output file
    char no_fltr_match[14] = {"no_fltr_match"};  //name for file containing variants that did not match any filter
    
    if (fltr_cnt) { //if one or more filters were provided
        
        //allocate FILE pointers for filtered variant output files
        //one extra pointer is allocated for variants that do not match any filter
        if ((fltr_ofp = calloc(fltr_cnt+1, sizeof(*fltr_ofp))) == NULL) {
            printf("print_unx_output: error - failed to generate file pointers for filtered output files. aborting...\n");
            abort();
        }
        
        //generate filtered variant output files
        for (i = 0; i < (fltr_cnt+1); i++) { //for all filtered variant output files
            
            if (i < fltr_cnt) {       //if generating a filtered variant output file
                p_nm = fltr[i].nm;    //point p_nm to the name of the filter
            } else {                  //if generating output file for variants that do not match any filter
                p_nm = no_fltr_match; //point p_nm to no_fltr_match string
            }
            
            //generate file name
            ret = snprintf(fltr_ofp_nm, MAX_LINE+1, "%s/%s_%s.txt", fltrd_dir, out_nm, p_nm);
            if (ret >= MAX_LINE+1 || ret < 0) {
                printf("print_UNX_output: error - failed to generate filtered output file name. aborting...\n");
                abort();
            }
            
            //store output file path for use when generating vmt file
            if (i < fltr_cnt) { //only store output file path for filter match files, not the no match file
                if ((fltr[i].path = malloc((strlen(fltr_ofp_nm)+1) * sizeof(*fltr[i].path))) == NULL) {
                    printf("print_UNX_output: error - failed to allocate memory for filter output file path. aborting...\n");
                    abort();
                }
                strcpy(fltr[i].path, fltr_ofp_nm);
            }
            
            //open output file
            if ((fltr_ofp[i] = fopen(fltr_ofp_nm, "w")) == NULL) {
                printf("print_UNX_output: error - failed to generate filtered output file. aborting...\n");
                abort();
            }
        }
    } else {
        printf("print_UNX_output: error - no filter detected. aborting...\n");
        abort();
    }
    
    //print output files
    char seq[MAX_LINE+1] = {0}; //array for converting binary-encoded seqs to character-encoded seqs
    int fltr_mtch_fnd = 0;      //tracks number of filters that a read matches
    int multi_pass_fltr = 0;    //tracks number of reads that match more than one filter
        
    for (i = 0; i < ctrg_cnt; i++) { //for every compact target
        
        bin2seq(seq, &ctrg[i].bsq, MAX_LINE+1);         //convert binary-encoded seq to char-encoded seq
        fprintf(all_ofp, "%d\t%s\n", ctrg[i].cnt, seq); //print variant to all variants output file
        
        fltr_mtch_fnd = 0; //zero filter match counter
        
        for (j = 0; j < fltr_cnt; j++) {         //for each filter
            if (test_filter(seq, fltr[j].sq)) {  //if seq is concordant with filter
                if (met->fltr_uniq[j]++ < cutoff) { //test cutoff, increment uniq seqs associated with filter
                    fprintf(fltr_ofp[j], "%d\t%s\n", ctrg[i].cnt, seq); //print variant to current filter out file
                    fltr[j].cnt++; //track number of variants printed to current filter out file
                }
                met->fltr_tot[j] += ctrg[i].cnt; //increment total number of reads concordant with current filter
                fltr_mtch_fnd++;                 //increment number of filters that current seq matches
            }
        }
        
        if (!fltr_mtch_fnd) { //if current sequence does not match any filters
            if (met->fltr_uniq[fltr_cnt]++ < cutoff) { //test cutoff, increment uniq seqs not associated with any filter
                fprintf(fltr_ofp[fltr_cnt], "%d\t%s\n", ctrg[i].cnt, seq); //print variant to no filter match out file
            }
            met->fltr_tot[fltr_cnt] += ctrg[i].cnt; //increment total number of reads with no filter matches
        
        } else if (fltr_mtch_fnd > 1) { //if seq matches more than one filter
            multi_pass_fltr++;          //increment number of reads with more than one filter match
        }
    }
    
    //close all variant output file
    if (fclose(all_ofp) == EOF) {
        printf("print_UNX_output: error - failed to close all.txt output file. aborting...\n");
        abort();
    }
    
    if (fltr_cnt) { //if one or more filters were provided
        
        //close filtered read output files
        for (i = 0; i < (fltr_cnt+1); i++) {
            if (fclose(fltr_ofp[i]) == EOF) {
                printf("print_UNX_output: error - failed to close filtered output file. aborting...\n");
                abort();
            }
        }
    }

    return;
}

/* test_filter: test whether read sequence is concordant with a filter sequence
 that contains degenerate bases */
int test_filter(char * seq, char * fltr)
{
    int i = 0;    //general purpose index
    int pass = 1; //flag that filter was passed
    
    //check whether each base in seq is a match to the corresponding base in fltr
    //this test includes matches to degenerate IUPAC base codes present in fltr
    for (i = 0, pass = 1; seq[i] && fltr[i] && pass; i++) {
        if (!is_dgnrt_mtch(seq[i], fltr[i])) { //if seq is not concordant with fltr
            pass = 0;                          //fail
        }
    }
    
    if (seq[i] || fltr[i]) { //if the end of seq or fltr was not reached
        pass = 0;            //fail
    }
    
    return pass; //return pass status
}

/* print_UNX_metrics: print unexpected read processing metrics file */
void print_UNX_metrics(unx_read_metrics * met, TDSPLY_filter * fltr, int fltr_cnt)
{
    int i = 0;                      //general purpose index
    int ret = 0;                    //snprintf return value
    char out_str[MAX_LINE+1] = {0}; //output string
    FILE * ofp = NULL;              //output file pointer

    //open processing metrics output file
    if ((ofp = fopen("processing_metrics.txt", "w")) == NULL) {
        printf("print_UNX_metrics: error - failed to generate processing metrics file. aborting...\n");
        abort();
    }
    
    printf("\n\n");
    
    //print number of reads processed
    ret = snprintf(out_str, MAX_LINE+1, "reads processed:  %10d\n", met->reads_processed);
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("print_UNX_metrics: error - error when generating processing metrics file line. aborting...\n");
        abort();
    }
    printf2_scrn_n_fl(ofp, out_str);
    
    //print number of unique sequences detected
    ret = snprintf(out_str, MAX_LINE+1, "unique sequences: %10d\n\n", met->uniq_seqs);
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("print_UNX_metrics: error - error when generating processing metrics file line. aborting...\n");
        abort();
    }
    printf2_scrn_n_fl(ofp, out_str);
    
    //print the number of filters that were applied
    snprintf(out_str, MAX_LINE+1, "%d filters were applied\n", fltr_cnt);
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("print_UNX_metrics: error - error when generating processing metrics file line. aborting...\n");
        abort();
    }
    printf2_scrn_n_fl(ofp, out_str);
    
    //print the unique and total read counts for each filter
    for (i = 0; i < fltr_cnt; i++) {
        ret = snprintf(out_str, MAX_LINE+1, "   %s\t%10d\t%10d\n", fltr[i].nm, met->fltr_uniq[i], met->fltr_tot[i]);
        if (ret >= MAX_LINE+1 || ret < 0) {
            printf("print_UNX_metrics: error - error when generating processing metrics file line. aborting...\n");
            abort();
        }
        printf2_scrn_n_fl(ofp, out_str);
    }
    
    //print the unique and total read counts for sequences that did not match any filter
    snprintf(out_str, MAX_LINE+1, "   other\t%10d\t%10d\n", met->fltr_uniq[fltr_cnt], met->fltr_tot[i]);
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("print_UNX_metrics: error - error when generating processing metrics file line. aborting...\n");
        abort();
    }
    printf2_scrn_n_fl(ofp, out_str);

    printf("\n\n");
    
    //close processing metrics output file
    if (fclose(ofp) == EOF) {
        printf("print_UNX_metrics: error - failed to close processing metrics file. aborting...\n");
        abort();
    }
    
    return;
}
