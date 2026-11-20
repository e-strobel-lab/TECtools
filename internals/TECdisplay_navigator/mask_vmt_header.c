//
//  mask_vmt_header.c
//  
//
//  Created by Eric Strobel on 11/18/26.
//

#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <string.h>

#include "../global/global_defs.h"

#include "../utils/io_management.h"

#include "../variant_maker/vmt_indicators.h"

#include "./TECdisplay_navigator_defs.h"
#include "./TECdisplay_navigator_structs.h"

#include "mask_vmt_header.h"

/* mask_vmt_header: use vmt format input values file to generate values file in which
 the vmt file header is substituted with a header that is compatible with standard
 TECdisplay_navigator processing. the vmt file header is stored for use when generating
 the output file(s) */
void mask_vmt_header(values_input * vals, vmt_header_text * vmt_hdr, char * out_dir_nm)
{
    extern const char xpctd_code[10]; //variant count code         'variants:'
    extern const char wt_code[4];     //wild type sequence code    'WT:'
    extern const char ref_code[5];    //reference target code      'REF:'
    
    int i = 0;                   //general purpose index
    char line[MAX_LINE+1] = {0}; //line storage
    
    char masked_vmt_nm[MAX_LINE+1] = {0}; //array for generating masked vmt file name
    int ret = 0;                          //snprintf return value
    
    //generate masked vmt file name
    ret = snprintf(masked_vmt_nm, MAX_LINE+1, "%s/%s_mskd_vmt.txt", out_dir_nm, vals->nm);
    if (ret >= MAX_LINE+1 || ret < 0) {
        printf("mask_vmt_header: error - failed to generate file name. aborting...\n");
        abort();
    }
    
    /* generate masked vmt output file */
    FILE * masked_vmt = NULL; //pointer for merged output file
    if ((masked_vmt = fopen(masked_vmt_nm, "w")) == NULL) {
        printf("mask_vmt_header: error - could not generate masked vmt output file. aborting...\n");
        abort();
    }
    
    //check formatting of vmt file header and store header lines for use in output file
    //vmt file header comprises three lines that begin with 'variants:', 'WT:', and 'REF:'
    char ** crnt_line = NULL; //pointer to current header line being set
    int vmt_header_error = 0; //flag that vmt file header error was detected
        
    //in each iteration of the loop, set crnt_line pointer to the vmt_hdr member that
    //will be used to store the current line. if header formatting is valid, store
    //the line
    for (i = 0; i < 3; i++) {
        if (get_line(line, vals->fp)) {
            switch (i) {
                case 0: //processing expected variant count header line
                    if (!memcmp(line, xpctd_code, strlen(xpctd_code))) {
                        crnt_line = &vmt_hdr->var;
                    } else {
                        vmt_header_error = 1;
                    }
                    break;
                    
                case 1: //processing wild type sequence line
                    if (!memcmp(line, wt_code, strlen(wt_code))) {
                        crnt_line = &vmt_hdr->wt;
                    } else {
                        vmt_header_error = 1;
                    }
                    break;
                    
                case 2: //processing reference sequence line
                    if (!memcmp(line, ref_code, strlen(ref_code))) {
                        crnt_line = &vmt_hdr->ref;
                    } else {
                        vmt_header_error = 1;
                    }
                    break;
                    
                default:
                    printf("mask_vmt_header: error - this should not be reachable. aborting...\n");
                    abort();
                    break;
            }
            
            if (vmt_header_error) { //vmt header format error detected, throw error and abort
                printf("mask_vmt_header: error - unexpected format for vmt file header. aborting...\n");
                abort();
            }
            
            //allocate memory and store copy of current header line
            if ((*crnt_line = malloc((strlen(line)+1) * sizeof(**crnt_line))) == NULL) {
                printf("mask_vmt_header: error - failed to allocate memory for vmt header storage. aborting...\n");
                abort();
            }
            strcpy(*crnt_line, line);
            
        } else { //if there are not at least three lines in the file, throw error and abort
            printf("mask_vmt_header: error - failed to store vmt header. check that vmt file format is correct. aborting...\n");
            abort();
        }
    }
        
    //print variant ids/seqs to file
    fprintf(masked_vmt, "variant_id\tseq\n"); //print header that is compatible with TECdisplay_navigator processing
    
    while (get_line(line, vals->fp)) { //print variant data lines to file
        
        //vmt files that were generated using multiple reference targets have reference targets interspersed with
        //variant targets. currently, the presence of multiple reference targets is not supported and will cause an
        //error. see TODO below for details
        
        //TODO: in principle, the tpr value of a given reference sequence could be used to find the next reference target, which can also be stored and included in the output file (and so on). not implementing now because, at a minimum, inclusion of reference targets interspersed with variant targets in the output file is likely complicated and at a minimum breaks the flow of existing functions.
        
        if (memcmp(line, ref_code, strlen(ref_code))) {
            fprintf(masked_vmt, "%s\n", line);
            
        } else {
            printf("mask_vmt_header: processing of vmt files that were generated using more than one reference target is not currently supported. please contact estrobel@buffalo.edu if you encounter this error, and I'll either help you come up with simple fix or implement this capability for you. aborting...\n");
            abort();
        }
        
    }
    
    //close masked vmt file
    if (fclose(masked_vmt) == EOF) {
        printf("mask_vmt_header: error - failed to close masked vmt output file. aborting...\n");
        abort();
    }
    
    //close input values file
    if (fclose(vals->fp) == EOF) {
        printf("mask_vmt_header: error - failed to close input values file. aborting...\n");
        abort();
    }
    
    //swap masked vmt file in place of input values file for next processing steps
    strcpy(vals->fn, masked_vmt_nm);          //store file name
    get_sample_name(masked_vmt_nm, vals->nm); //get sample name from file name
    get_file(&(vals->fp), masked_vmt_nm);     //set file pointer to values file
    
    return;
}
