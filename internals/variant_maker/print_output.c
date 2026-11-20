//
//  print_output.c
//  
//
//  Created by Eric Strobel on 8/29/24.
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <time.h>

#include "../global/global_defs.h"
#include "../global/global_structs.h"

#include "../seq_utils/basemap.h"

#include "./variant_maker_defs.h"
#include "./variant_maker_structs.h"
#include "./constant_seqs.h"
#include "./vmt_indicators.h"
#include "./vmt_suffix.h"
#include "./make_barcodes.h"
#include "./bc_ind.h"

#include "print_output.h"

/* print_output: print variants to output file */
void print_output(names * nm, basemap * bmap, int vTmpCnt, int varCnt, char * out_dir, int append_priming, int append_barcode, FILE * fp_brcd, int first_bc_2_use, int bcs_per_var, char * lnkr, int make_fasta, int lib_type)
{
    //print_output rules: barcodes and priming sites are only included in fasta file output. barcodes
    //and priming sites are omitted from the vmt file output for simplicity when using vmt files for
    //analytical purposes
    
    extern fasta *vrnts;       //array of variant sequences
    extern uint64_t v_indx;    //index for vrnts array
    
    extern const char xpctd_code[10]; //variant count code         'variants:'
    extern const char wt_code[4];     //wild type sequence code    'WT:'
    extern const char ref_code[5];    //reference target code      'REF:'
    extern const char tpr_code[5];    //targets per reference code 'TPR:'
    extern const char vbs_code[5];    //variable bases code:       'VBS:'
    extern const char cnst_code[7];   //constants code             'const:'
    
    extern char vmt_suffix[4]; //variant maker targets file suffix
    
    srand(time(NULL));
    
    int i = 0; //general purpose index
    int j = 0; //general purpose index
    int k = 0; //general purpose index
    int c = 0; //constant insertion index
    int d = 0; //constant deletion index
    
    int ret = 0;          //variable for storing snprintf return value
    int printed_vb = 0;   //flag that first vb of a variant template was printed
    int filtered_tot = 0; //total number of variants after filtering
    
    int trgs_per_ref = 0; //targets made per reference sequence
    
    for (i = 0; i < MAXREF; i++) {
        filtered_tot += bmap[i].cnt[FILTERED];
    }
    
    char checkname[MAX_LINE] = {0};
    char vb_nm[MAX_VBASE_NAME_FIELD+1]={0}; //array for assembling variant attributes during name construction
    
    FILE * out_fp = NULL;        //output file pointer
    char out_nm[MAX_LINE] = {0}; //output file name
    
    //construct variant output file name
    ret = snprintf(out_nm, MAX_LINE, "./%s/%s_variants.%s", out_dir, nm->vTmp, vmt_suffix);
    if (ret >= MAX_LINE || ret < 0) {
        printf("print_output: error - error when constructing variant output file name. aborting...\n");
        abort();
    }
    
    //generate output file
    if ((out_fp = fopen(out_nm, "w")) == NULL) {
        printf("print_output: ERROR - could not generate variants output file. aborting...\n");
        abort();
    }
    
    FILE * fasta_fp = NULL;          //fasta file pointer
    char fasta_nm[MAX_LINE+1] = {0}; //fasta file name
    
    if (make_fasta) {
        //construct variant fasta file name and generate fasta file
        ret = snprintf(fasta_nm, MAX_LINE, "./%s/%s_variants.fa", out_dir, nm->vTmp);
        if (ret >= MAX_LINE || ret < 0) {
            printf("print_output: error - error when constructing variant fasta file name. aborting...\n");
            abort();
        }

        if ((fasta_fp = fopen(fasta_nm, "w")) == NULL) {
            printf("print_output: ERROR - could not generate variants fasta file. aborting...\n");
            abort();
        }
    }
    
    //if appending barcode and making fasta file, a file that links the concise variant names used
    //in the fasta output file to verbose variant names in the vmt output file is generated
    int make_link = 0;               //flag that link file should be made
    FILE * link_fp = NULL;           //link file pointer
    char link_nm[MAX_LINE+1] = {0};  //link file name
    
    if (append_barcode && make_fasta) {
        make_link = 1;
        
        //construct link file name and generate link file
        ret = snprintf(link_nm, MAX_LINE, "./%s/%s_variants.lnk", out_dir, nm->vTmp);
        if (ret >= MAX_LINE || ret < 0) {
            printf("print_output: error - error when constructing link file name. aborting...\n");
            abort();
        }

        if ((link_fp = fopen(link_nm, "w")) == NULL) {
            printf("print_output: ERROR - could not generate link file. aborting...\n");
            abort();
        }
    }
    
    if (append_barcode) {                                                  //if appending barcode
        fprintf(out_fp, "%s%d\n", xpctd_code, filtered_tot * bcs_per_var); //tot vars is filtered_tot * bcs_per_var
    } else {                                                               //otherwise,
        fprintf(out_fp, "%s%d\n", xpctd_code, filtered_tot);               //tot vars is filtered_tot
    }
    print_reference_seq(out_fp, bmap[0].wt->nm, bmap[0].wt->sq, wt_code, lib_type); //print WT sequence
    
    //print variants to the output file
    for (i = 0, j = 0; i < v_indx; i++) {
        if (strstr(vrnts[i].nm, "REF") != NULL) {
            
            //printing a reference sequence, append the number of targets
            //that were generated by that reference to "REF"
            if (j < vTmpCnt) { //check that basemap array bounds are not exceeded
                
                sprintf(checkname, "%s%s_%s", ref_code, bmap[j].wt->nm, bmap[j].nm);
                if (strcmp(vrnts[i].nm, checkname)) {
                    printf("print_output: error - unexpected reference target name. aborting...\n");
                    abort();
                }
                
                //print number of targets produced from the current reference sequence
                if (append_barcode) { //if appending barcodes, multiply by barcode replicates
                    trgs_per_ref = bmap[j].cnt[FILTERED] * bcs_per_var;
                } else { //otherwise, just used filtered variant count
                    trgs_per_ref = bmap[j].cnt[FILTERED];
                }
                fprintf(out_fp, "%s|%s%d", vrnts[i].nm, tpr_code, trgs_per_ref); //print targets per ref
                
                //print list of variable bases in current reference
                fprintf(out_fp, "|%s", vbs_code);
                for (k = 0, printed_vb = 0; bmap[j].nts[k] && k < MAXLEN; k++) {
                    if (bmap[j].nts[k] == '*') {  //if nucletide is variable
                        if (printed_vb) {         //if a variable base has already been printed
                            fprintf(out_fp, "_"); //print an underscore delimiter
                        } else {                  //otherwise
                            printed_vb = 1;       //set flag that the first variable base was printed
                        }
                        
                        mk_vbase_nm(&bmap[j], k, vb_nm, MAX_VBASE_NAME_FIELD+1, '\0'); //assemble vbase name
                        fprintf(out_fp, "%s", vb_nm); //print vbase name to file
                    }
                }
                
                if (bmap[j].ci_cnt || bmap[j].d_cnt) {
                    fprintf(out_fp, "|%s", cnst_code);
                    
                    //print constant insertions
                    for (c = 0; c < bmap[j].ci_cnt; c++) {
                        mk_vbase_nm(&bmap[j], bmap[j].ci_ix[c], vb_nm, MAX_VBASE_NAME_FIELD+1, '\0'); //assemble vbase name
                        fprintf(out_fp,"%s", vb_nm);                      //print vbase_name to file
                        if (c+1 < bmap[j].ci_cnt || bmap[j].d_cnt) { //check if there are more constants to print
                            fprintf(out_fp, "_");                    //if so, print '_' delimiter
                        }
                        
                    }
                    
                    //print constant deletions
                    for (d = 0; d < bmap[j].d_cnt; d++) {
                        mk_vbase_nm(&bmap[j], bmap[j].d_ix[d], vb_nm, MAX_VBASE_NAME_FIELD+1, '\0'); //assemble vbase name
                        fprintf(out_fp, "%s", vb_nm);    //print vbase_name to file
                        if (d+1 < bmap[j].d_cnt) { //check if there are more deletions to print
                            fprintf(out_fp, "_");  //if so, print '_' delimiter
                        }
                    }
                }
                
                print_reference_seq(out_fp, NULL, vrnts[i].sq, ref_code, lib_type); //print reference sequence
                j++; //increment basemap index
                
            } else {
                printf("print_output: error - >%d reference targets were generated for %d variant templates. aborting...\n", j, vTmpCnt);
                abort();
            }
        } else {
            if (append_barcode) { //print variant sequence that contains a barcode
                print_barcoded_variant(out_fp, fasta_fp, link_fp, &vrnts[i], i, append_priming, lnkr, vTmpCnt, fp_brcd, first_bc_2_use, bcs_per_var, make_fasta, make_link, lib_type);
            } else { //print variant sequence that does not contain a barcode
                print_standard_variant(out_fp, fasta_fp, &vrnts[i], i, append_priming, lib_type, 1, make_fasta);
            }
        }
    }
    
    //close output file
    if (fclose(out_fp) == EOF) {
        printf("print_output: error - error occurred when closing variant output file. Aborting program...\n");
        abort();
    }
    
    //close fasta file
    if (make_fasta) {
        if (fclose(fasta_fp) == EOF) {
            printf("print_output: error - error occurred when closing variant fasta file. Aborting program...\n");
            abort();
        }
    }
    
    return;
}

/* print_reference_seq: print reference sequence to output file */
void print_reference_seq(FILE * out_fp, char * nm, char * seq, const char * type, int lib_type)
{
    extern const char wt_code[4];  //wild type sequence code 'WT:'
    extern const char ref_code[5]; //reference target code   'REF:'
    extern char scbc_ref[15];      //sc barcode reference seq
    
    int i = 0; //general purpose index
    
    if (!strcmp(type, wt_code)) {             //if printing wild type reference
        fprintf(out_fp, "%s%s", wt_code, nm); //print WT designator and sequence name
        
    } else if (!strcmp(type, ref_code)) { //if printing variable base reference seq
        ;                                 //do nothing, preceding text is printed in print_output function
        
    } else {
        printf("print_reference_seq: error - unrecognized reference seq type. aborting...\n");
        abort();
    }
    
    if (lib_type == TECPROBE_MUX_DBL_BC_LIB) {
        fprintf(out_fp, "\t%s%s\n", scbc_ref, seq); //print reference sc barcode + sequence
    } else {
        fprintf(out_fp, "\t%s\n", seq); //print sequence
    }
    
    return;
}

/* print_standard_variant: print variant sequence that does not contain a barcode */
void print_standard_variant(FILE * out_fp, FILE * fasta_fp, fasta * var, int crrnt_var, int append_priming, int lib_type, int make_vmt, int make_fasta)
{
    if (make_vmt && out_fp == NULL) {
        printf("print_standard_variant: error - vmt file cannot be made because vmt file pointer is NULL. aborting...\n");
        abort();
    } else if (make_fasta && fasta_fp == NULL) {
        printf("print_standard_variant: error - fasta file canot be made because fasta file pointer is NULL. aborting...\n");
        abort();
    }
    
    //extern fasta *vrnts;    //array of variant sequences
    
    extern char * fwd2use;  //forward priming site to use
    extern char * rev2use;  //reverse priming site to use
        
    int i = 0; //general purpose index
     
    char seq[MAX_LINE+1] = {0};  //array to store sequence
    int len = 0;                 //length of sequence
    
    char * rndm_spcr = NULL; //pointer for storing randomized spacer sequence, if necessary
    
    int trg_start_indx = 0;      //index at which target starts
    int trg_end_indx = 0;        //index 1 char after target end
    char * target_start = NULL;  //pointer to target start
    
    //calculate output sequence length
    len += strlen(var->sq);
    len += append_priming ? (strlen(fwd2use) + strlen(rev2use)) : 0;
    
    if (len >= MAX_LINE) { //check that output sequence will fit in array
        printf("print_barcoded_variant: ERROR - sequence is too long (%d nucleotides). aborting\n", len);
    }

    //assemble output sequence
    if (append_priming) {             //if appending priming sites
        strcat(seq, fwd2use);         //append the forward priming site sequence
    }
    
    trg_start_indx = strlen(seq);        //store target start index
    strcat(seq, var->sq);                //append variant sequence
    target_start = &seq[trg_start_indx]; //set target start pointer
    trg_end_indx = strlen(seq);          //set target end index
    
    //when generating a designed TECdisplay libary, it is necessary to include
    //5 random DNA bases between the target sequence and the downstream priming
    //site. including complex sequence here improves cluster identification
    if (append_priming && lib_type == TECDISPLAY_LIB) {
        mk_rndm_DNA_str(&rndm_spcr, 5); //make a random 5 DNA base string
        strcat(seq, rndm_spcr);         //append random spacer to sequence
        free(rndm_spcr);                //free memory that stored random spacer string
        rndm_spcr = NULL;               //set random spacer pointer to NULL
    }
    
    if (append_priming) {             //if appending priming sites
        strcat(seq, rev2use);         //append the reverse priming site sequence
    }
    
    //print output sequence to file(s)
    if (make_fasta) { //if make fasta option was provided, print full variant seq to fasta file
        fprintf(fasta_fp, ">var%05d\n%s\n", crrnt_var /*vrnts[crrnt_var].nm*/, seq);
    }
    
    if (make_vmt) {
        seq[trg_end_indx] = '\0'; //terminate string after barcode for printing to standard targets file
        fprintf(out_fp, "%s\t%s\n", var->nm, target_start); //print variant to standard output file
    }
}

/* print_barcoded_variant: print variant that contains barcode */
void print_barcoded_variant(FILE * out_fp, FILE * fasta_fp, FILE * link_fp, fasta * var, int crrnt_var, int append_priming, char * lnkr, int vTmpCnt, FILE * fp_brcd, int first_bc_2_use, int bcs_per_var, int make_fasta, int make_link, int lib_type)
{
    if (out_fp == NULL) {
        printf("print_barcoded_variant: error - vmt file cannot be made because vmt file pointer is NULL. aborting...\n");
        abort();
    } else if (make_fasta && fasta_fp == NULL) {
        printf("print_barcoded_variant: error - fasta file canot be made because fasta file pointer is NULL. aborting...\n");
        abort();
    }
    
    
    //extern fasta *vrnts;    //array of variant sequences
    extern uint64_t v_indx; //index for vrnts array
    
    extern char * fwd2use;                  //forward priming site to use
    extern char * rev2use;                  //reverse priming site to use
    extern char pra1_m01_to_m24[25];        //PRA1 adapter (-1 to -24 positions
    extern char c3sc_BC[C3SC_BRCD_CNT][34]; //array of barcoded C3SC sequences
    extern char c3[20];                     //c3 sequence
    
    char * dbl_BC_fwd = NULL;     //pointer for allocating memory when constructing double BC fwd2use sequence
    int dbl_BC_fwd_array_len = 0; //length of double BC fwd2use array
    int ret_dBCf = 0;             //snprintf return value, used when generated double BC fwd2use sequence
    
    static int crnt_c3sc_BC = 0; //current C3SC barcode to use for doubly-barcoded variants
                                 //this variable must be static so that all barcodes are used
                                 //in sequence before they are reused
    
    int make_DNA_QC = 0;             //flag to make DNA QC sequences //TODO: make option?
    extern char vra5[22];            //vra5 sequence
    extern char pra1_m25_to_m50[27]; //upstream promoter sequence, needed when including vra5
    
    extern char bc1_ind[3];
    extern char bc2_ind[4];
    
    int i = 0; //general purpose index
    
    static int bc_cnt = 0;              //barcode count
    
    char crrnt_bc[MAX_LINE+1] = {0};    //current barcode
    static int bc_indx = 0;             //current barcode index
    
    char scnd_bc[MAX_LINE+1] = {0};     //secondary barcode
    static int scnd_bc_indx = 0;        //secondary barcode index
    
    int bc2_indx_2_print = BC2_INDX_2_PRINT_INIT; //barcode index to print to variant name
    
    static int incld_lnkr = 1;          //flag to include linker; set to TRUE by default
    
    int trg_start_indx = 0;      //index at which target starts
    int trg_end_indx = 0;        //index 1 char after target end
    char * target_start = NULL;  //pointer to target start
    char * sc_start = NULL;      //start of barcoded structure cassette
    
    //MAKE_DNA_QC mode can only be run if library type is singly-barcoded TECprobe-MUX
    if (make_DNA_QC && (lib_type != TECPROBE_MUX_SGL_BC_LIB || !append_priming)) {
        printf("print_barcoded_variant: error - make_DNA_QC requires that library type be TECprobe-MUX-SGL-BC and that the append priming option be turned on. aborting...\n");
        abort();
    }
    
    if (crrnt_var == 1) {                            //if processing first variant
        bc_cnt = read_bcFile(fp_brcd, HEADER, crrnt_bc, MAX_LINE+1); //parse barcode file header
        
        if (first_bc_2_use > bc_cnt) { //check that first barcode id to use is less than max barcode id
            printf("print_barcoded_variant: ERROR - id of first barcode to use cannot be greater than the number of barcodes provided in the barcodes file. aborting...\n");
            abort();
        } else {
            for (i = 1; i < first_bc_2_use; i++) {
                if ((bc_indx = read_bcFile(fp_brcd, BC_LINE, crrnt_bc, MAX_LINE+1)) == -1) { //get barcode
                    printf("print_output: ERROR - too few barcodes. %llu barcodes are required to barcode each variant %d times. aborting...\n", (long long unsigned int)((v_indx-vTmpCnt)*bcs_per_var), bcs_per_var);
                    abort();
                }
            }
        }
        
        //set linker
        if (!strcmp(lnkr, "exclude")) {   //if excluding linker
            incld_lnkr = 0;               //set include linker flag to false
        }
    }
    
    int ret_c = 0; //concise name snprintf return value
    int ret_v = 0; //verbose name snprintf return value
    
    char cncs_nm[MAX_LINE+1] = {0}; //concise variant name
    char vrbs_nm[MAX_LINE+1] = {0}; //verbose variant name
    
    char seq[MAX_LINE+1] = {0}; //output sequence
    int len = 0;                //length of output sequence
    
    for (i = 0; i < bcs_per_var; i++) { //run loop for every barcode that will be assigned to the variant
        
        seq[0] = '\0'; //reset seq array
        
        if ((bc_indx = read_bcFile(fp_brcd, BC_LINE, crrnt_bc, MAX_LINE+1)) == -1) { //get barcode
            printf("print_output: ERROR - too few barcodes. %llu barcodes are required to barcode each variant %d time(s). aborting...\n", (long long unsigned int)((v_indx-vTmpCnt)*bcs_per_var), bcs_per_var);
            abort();
            
        } else {
            //calculate output sequence length
            len += strlen(var->sq);
            len += append_priming ? (strlen(fwd2use) + strlen(rev2use)) : 0;
            len += incld_lnkr ? strlen(lnkr) : 0;
            len += strlen(crrnt_bc);
            
            if (len >= MAX_LINE) { //check that sequence will fit in array
                printf("print_barcoded_variant: ERROR - sequence is too long (%d nucleotides). aborting...\n", len);
            }

            //assemble output sequence
            
            if (make_DNA_QC) {     //if including vra5 sequence
                strcat(seq, vra5); //append vra5 sequence
                
                if ((scnd_bc_indx = read_bcFile(fp_brcd, BC_LINE, scnd_bc, MAX_LINE+1)) == -1) { //get barcode
                    printf("print_output: ERROR - too few barcodes. %llu barcodes are required to barcode each variant %d time(s).\nNOTE: this error occurred when attempting to read a secondary barcode for inclusion downstream of the vra5 sequence.\n aborting...\n", (long long unsigned int)((v_indx-vTmpCnt)*bcs_per_var), bcs_per_var);
                    abort();
                } else {
                    strcat(seq, scnd_bc); //append second barcode
                    if (bc2_indx_2_print == BC2_INDX_2_PRINT_INIT) {
                        bc2_indx_2_print = scnd_bc_indx;
                    } else {
                        printf("print_output: bc2_indx_2_print is not set to initial value. aborting...\n");
                        abort();
                    }
                }
                
                //append upstream promoter segment, remaining promoter segment
                //is appended below when 'fwd2use' is appended to sequence
                strcat(seq, pra1_m25_to_m50);
            }
            
            if (append_priming) { //if appending priming sites
                
                if (lib_type == TECPROBE_MUX_DBL_BC_LIB) { //if generating doubly-barcoded TECprobe-MUX library
                    
                    //for doubly-barcoded TECprobe-MUX libraries, the fwd2use sequence must be generated by
                    //appending the C3SC-barcode sequence to the -1 to -24 segment of the PRA1 promoter. the
                    //promoter segment is not included in the constant C3SC-barcode sequence arrays so that
                    //the arrays can be used for other applications in a modular way (e.g. for generating
                    //test data read sequences)
                    
                    //determine the length of the dbl_BC_fwd sequence to be constructed
                    //and allocate memory for the sequence. +1 is included in array len
                    //for the terminating null to simplify code since dbl_BC_fwd_array_len
                    //is used several times below
                    dbl_BC_fwd_array_len = strlen(pra1_m01_to_m24) + strlen(c3sc_BC[crnt_c3sc_BC]) + 1;
                    if ((dbl_BC_fwd = malloc(dbl_BC_fwd_array_len * sizeof(*dbl_BC_fwd))) == NULL) {
                        printf("print_output: error - failed to allocate memory for doubly-barcoded TECprobe-MUX library forward priming site. aborting...\n");
                        abort();
                    }
                    
                    //generate forward priming site by appending the C3SC-barcode to the -1 to -24 segment of PRA1
                    //crnt_c3sc_BC is incremented here so that printed value below is +1
                    ret_dBCf = snprintf(dbl_BC_fwd, dbl_BC_fwd_array_len, "%s%s", pra1_m01_to_m24, c3sc_BC[crnt_c3sc_BC++]);
                    if (ret_dBCf > dbl_BC_fwd_array_len || ret_dBCf < 0) {
                        printf("print_output: error - forward sequence for doubly-barcoded TECprobe-MUX variant is too long. aborting...\n");
                        abort();
                    }
                    fwd2use = dbl_BC_fwd; //set forward priming site to use from barcoded C3SC array
                    
                    if (bc2_indx_2_print == BC2_INDX_2_PRINT_INIT) { //test bc2_indx_2_print initialization
                        bc2_indx_2_print = crnt_c3sc_BC;             //set bc2 index to print in variant name
                    } else {
                        printf("print_output: bc2_indx_2_print is not set to initial value. aborting...\n");
                        abort();
                    }
                    
                    if (crnt_c3sc_BC >= C3SC_BRCD_CNT) {   //if all C3SC barcodes have been used
                        crnt_c3sc_BC = 0;                  //reset current c3sc barcode index to 0
                    }
                }
                
                strcat(seq, fwd2use); //append the forward priming site sequence
                
                if (lib_type == TECPROBE_MUX_DBL_BC_LIB) {  //if generating doubly-barcoded TECprobe-MUX library
                    sc_start = &seq[strlen(pra1_m01_to_m24) + strlen(c3)]; //set pointer to SC-barcode start
                }
            }
            
            trg_start_indx = strlen(seq);        //store target start index
            strcat(seq, var->sq);                //append variant sequence
            target_start = &seq[trg_start_indx]; //set pointer to target start
            trg_end_indx = strlen(seq);          //store target end index
            
            if (incld_lnkr) {                 //if including linker sequence
                strcat(seq, lnkr);            //append linker sequence
            }
            
            strcat(seq, crrnt_bc);            //append barcode
            
            if (append_priming) {             //if appending priming sites
                strcat(seq, rev2use);         //append the reverse priming site sequence
            }
            
            //if make fasta option was provided, print full variant seq to fasta file
            if (make_fasta) {
                
                if (!make_DNA_QC && lib_type != TECPROBE_MUX_DBL_BC_LIB) {
                    ret_c = snprintf(cncs_nm, MAX_LINE, "var%05d_%s%05d",  crrnt_var, bc1_ind, bc_indx);
                    if (ret_c >= MAX_LINE || ret_c < 0) {
                        printf("print_barcoded_variant: error - failed to generate variant name. aborting...\n");
                        abort();
                    }
                    
                } else {
                    ret_c = snprintf(cncs_nm, MAX_LINE, "var%05d_%s%05d_%s%05d", crrnt_var, bc1_ind, bc_indx, bc2_ind, bc2_indx_2_print);
                    if (ret_c >= MAX_LINE || ret_c < 0) {
                        printf("print_barcoded_variant: error - failed to generate variant name. aborting...\n");
                        abort();
                    }
                    bc2_indx_2_print = BC2_INDX_2_PRINT_INIT;
                }
                
                fprintf(fasta_fp, ">%s\n%s\n", cncs_nm, seq);
            }
            
            //print output sequence to vmt file
            ret_v = snprintf(vrbs_nm, MAX_LINE, "%s_%05d", var->nm, crrnt_var);
            if (ret_v >= MAX_LINE || ret_v < 0) {
                printf("print_barcoded_variant: error - failed to generate variant name. aborting...\n");
                abort();
            }
            
            //print var to std output file. for most applications this is just the variant sequence
            //doubly-barcoded TECprobe-MUX vmt targets include the barcoded structure cassette
            seq[trg_end_indx] = '\0'; //terminate string after barcode for printing to standard targets file
            fprintf(out_fp, "%s\t%s\n", vrbs_nm, (lib_type == TECPROBE_MUX_DBL_BC_LIB) ? sc_start : target_start);
            
            //if making link file, print record of verbose/concise names and associated barcode(s)
            if (make_link) {
                if (make_DNA_QC) {
                    fprintf(link_fp, "%s\t%s\t%s\t%s\n", vrbs_nm, cncs_nm, crrnt_bc, scnd_bc);
                } else {
                    fprintf(link_fp, "%s\t%s\t%s\n", vrbs_nm, cncs_nm, crrnt_bc);
                }
            }
        }
        
        //if library type is doubly-barcoded TECprobe-MUX, free memory that was used
        //to generate fwd2use sequence and reset pointer to NULL for next iteration
        if (lib_type == TECPROBE_MUX_DBL_BC_LIB) {
            free(dbl_BC_fwd);
            dbl_BC_fwd = NULL;
        }
    }
}

/* mk_rndm_DNA_str: make DNA sequence composed of n random bases */
//NOTE: memory is allocated in function and needs to be freed elsewhere
void mk_rndm_DNA_str(char ** p_str, int n)
{
    if (*p_str != NULL) { //pointer to string must be NULL because mem is allocated below
        printf("mk_rndm_DNA_str: error - input char ** must point to a null pointer. aborting...\n");
        abort();
        
    } else if (((*p_str) = malloc((n+1) * sizeof(**p_str))) == NULL) { //allocate memory
        printf("mk_rndm_DNA_str: error - failed to allocate memory for string. aborting...\n");
        abort();
    }
    
    const char N_bases[5] = "ATGC"; //base lookup for full randomization
    int i = 0;                      //general purpose index
    
    //for each position of string len n, select a random DNA base
    for (i = 0; i < n; i++) {
        (*p_str)[i] = N_bases[rand() % strlen(N_bases)];
    }
    
    (*p_str)[i] = '\0'; //terminate string
    //printf("%s\n", *p_str);
    
    return;
}
