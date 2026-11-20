//
//  TECdisplay_navigator.c
//  
//
//  Created by Eric Strobel on 7/2/22.
//

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <getopt.h>
#include <ctype.h>
#include <sys/stat.h>
#include <math.h>

#include "../utils/io_management.h"
#include "../utils/debug.h"

#include "../seq_utils/isDNAbase.h"
#include "../seq_utils/isIUPACbase.h"
#include "../seq_utils/ispair.h"
#include "../seq_utils/is_dgnrt_mtch.h"
#include "../seq_utils/test_possible_pairs.h"

#include "../variant_maker/vmt_suffix.h"

#include "./TECdisplay_navigator_defs.h"
#include "./TECdisplay_navigator_structs.h"
#include "./mask_vmt_header.h"
#include "./merge_values_files.h"
#include "./parse_reference.h"
#include "./parse_constraints.h"
#include "./filter_values.h"

int main(int argc, char *argv[])
{
    extern int debug; //flag to run debug mode
    
    extern char vmt_suffix[4];
    
    values_input vals[MAX_VALS] = {0};         //storage for sample name, file name, and file pointer of values files
    int file_type = DATA_TYPE_INIT;            //values file type
    
    char cons_nm[MAX_NAME+1] = {0};            //storage for constraints file name
    FILE * fp_cons = NULL;                     //pointer to constraints file
    
    int vals_cnt = 0;                          //number of values files provided
    int cons_provided = 0;                     //number of constraint files provided
    int out_nm_provided = 0;                   //number of output directory names provided
    int out_prfx_provided = 0;                 //number of output prefixes provided
    int nonstandard = 0;                       //flag that input is non-standard format
    int exclude = 0;                           //flag to exclude variants that match any constraint
    
    char out_dir_nm[MAX_NAME] = {0};           //array to store output directory name
    char out_prefix[MAX_NAME] = {0};           //array to store output prefix
    
    /****** parse options using getopt_long ******/
    int c = -1;
    int option_index = 0;
    
    while (1) {
        static struct option long_options[] =
        {
            {"values",        required_argument,  0,  'v'},  //values file input
            {"constraints",   required_argument,  0,  'c'},  //constraints file input
            {"debug",   	  required_argument,  0,  'd'},  //turn on debug mode
            {"out-name",      required_argument,  0,  'o'},  //set output directory name
            {"out-prefix",    required_argument,  0,  'f'},  //set output file prefix
            {"non-standard",  no_argument,        0,  'n'},  //set flag that input is non-standard format
            {"exclude",       no_argument,        0,  'x'},  //exclude variants that match any constraint
            {0, 0, 0, 0}
        };
        
        c = getopt_long(argc, argv, "v:c:d:o:f:nx", long_options, &option_index);
        
        if (c == -1) {
            break;
        }
        switch (c) {
            case 0: /*printf("long option\n");*/ break;
                
           
            case 'v': //get values file
                if (vals_cnt < MAX_VALS && file_type != VMT_FILE) {     //check that MAX_VALS will not be exceeded
                                                                        //and that no more than 1 vmt file was provided
                    //set file info
                    strcpy(vals[vals_cnt].fn, argv[optind-1]);          //store file name
                    get_sample_name(argv[optind-1], vals[vals_cnt].nm); //get sample name from file name
                    get_file(&(vals[vals_cnt].fp), argv[optind-1]);     //set file pointer to values file
                    
                    //identify file suffix. set pointer to last char in file name, then
                    //iterate upstream until a '.' is found as the preceding character
                    vals[vals_cnt].sffx = &vals[vals_cnt].fn[strlen(vals[vals_cnt].fn)];
                    while ((uint64_t)(vals[vals_cnt].sffx) != (uint64_t)(vals[vals_cnt].fn) && vals[vals_cnt].sffx[-1] != '.') {
                        vals[vals_cnt].sffx = &vals[vals_cnt].sffx[-1];
                    }
                    
                    //set file type
                    if (!vals_cnt) { //if processing first input values file
                        
                        if (!strcmp(vals[vals_cnt].sffx, "txt")) { //file is text file
                            file_type = TXT_FILE;
                            
                        } else if (!strcmp(vals[vals_cnt].sffx, vmt_suffix)) { //file is vmt file
                            file_type = VMT_FILE;
                            
                        } else { //no other file types are recognized
                            printf("TECdisplay_navigator: error - unexpected file type for values file. expected text (.txt) or variant maker targets (.%s) files. aborting...\n", vmt_suffix);
                            abort();
                        }
                        
                    } else if (strcmp(vals[vals_cnt].sffx, "txt")) { //test that all files have '.txt' suffix
                                                                     //(multiple inputs must all have '.txt' suffix)
                        printf("TECdisplay_navigator: error - expected multiple input values files to all be text files with the suffix '.txt'. aborting...\n");
                        abort();
                    }

                    vals_cnt++; //count values files provided
                    
                } else if (vals_cnt >= MAX_VALS) { //values file input exceeded maximum
                    printf("TECdisplay_navigator: error - too many values files were provided. the maximum is %d. aborting...\n", MAX_VALS);
                    abort();
                    
                } else if (file_type == VMT_FILE) { //more than one vmt file provided
                    printf("TECdisplay_navigator: error - when splitting a vmt file, no more than one input values file should be provided. aborting...\n");
                    abort();
                }
                break;
            
            case 'c': //get constraints file
                if (!cons_provided) {                         //check that a constraints file was not previously provided
                    get_file(&(fp_cons), argv[optind-1]);     //set file pointer to constraints file
                    get_sample_name(argv[optind-1], cons_nm); //get sample name from constraints file name
                    cons_provided++;                          //count constraints files provided
                } else {
                    printf("TECdisplay_navigator: error - more than one constraints file was provided. aborting..\n");
                    abort();
                }
                break;
                
            case 'o': //set output_directory name
                if (!out_nm_provided) {                        //check that output directory was not previously provided
                    if (strlen(argv[optind-1]) < (MAX_NAME)) { //check output directory name length
                        strcpy(out_dir_nm, argv[optind-1]);    //store output directory name
                    } else {
                        printf("TECdisplay_navigator: error - output directory name is longer than the maximum length (%d). setting output directory to default name 'out'.\n", MAX_NAME);
                    }
                    out_nm_provided++; //increment output name counter
                    
                } else {
                    printf("TECdisplay_navigator: error - more than one output directory name was provided. aborting\n");
                    abort();
                }
                break;
                
            case 'f': //set output file prefix
                if (!out_prfx_provided) {                      //check that output prefix was not previously provided
                    if (strlen(argv[optind-1]) < (MAX_NAME)) { //check output prefix name length
                        strcpy(out_prefix, argv[optind-1]);    //store output prefix name
                    } else {
                        printf("TECdisplay_navigator: error - output prefix name is longer than the maximum length (%d). aborting...\n", MAX_NAME);
                        abort();
                    }
                    out_prfx_provided++; //increment output name counter
                    
                } else {
                    printf("TECdisplay_navigator: error - more than one output prefix name was provided. aborting\n");
                    abort();
                }
                break;
            
            case 'n': //turn on flag that input is non-standard format
                nonstandard = 1;
                break;
                
            case 'x': //turn on flag to exclude variants that match any constraint
                exclude = 1;
                break;
                
            case 'd': //turn on debug mode
                debug = 1;
                break;
                
            default:
                printf("error: unrecognized option. Aborting program...\n");
                abort();
        }
    }
    
    if (optind < argc) {
        printf("\nnon-option ARGV-elements:\n");
        while (optind < argc)
            printf("\n%s \n", argv[optind++]);
        putchar('\n');
        printf("Aborting program.\n\n");
        abort();
    }
    /*********** end of option parsing ***********/

    //if processing vmt file, check that nonstandard option was provided
    if (file_type == VMT_FILE && !nonstandard) {
        printf("TECdisplay_navigator: error - the 'non-standard' (-n) option must be provided when processing vmt files. aborting...\n");
        abort();
    }
    
    /* make output directory */
    if (!out_dir_nm[0]) {          //if no output directory name was provided
        strcpy(out_dir_nm, "out"); //if not, set output directory name to "out"
    }
    mk_out_dir(out_dir_nm);        //make output directory
    
    
    vmt_header_text vmt_hdr = {NULL, NULL, NULL};        //storage for vmt file header
    if (file_type == VMT_FILE) {                         //if processing vmt file
        mask_vmt_header(&vals[0], &vmt_hdr, out_dir_nm); //store header, generate file with compatible header
    }
    
    /* merge multiple input files into a single file. if only one input file is supplied, it is still
     processed by the merge_values_files function to append the sample name to the column headers. as
     written, this is required in the get_sample_info function later */
    char merged_out_nm[MAX_LINE] = {0}; //merged output filename
    
    if (!out_dir_nm[0]) {                                        //if no output directory name was provided
        sprintf(merged_out_nm, "%s/merged_out.txt", out_dir_nm); //set merged values file name to merged_out.txt
    } else {                                                                    //otherwise
        sprintf(merged_out_nm, "%s/%s_merged_out.txt", out_dir_nm, out_dir_nm); //set to <out_dir_nm>_merged_out.txt
    }
    merge_values_files(&vals[0], vals_cnt, merged_out_nm, nonstandard); //merge input files
    
    FILE * ipt = NULL;                               //pointer to merged values file
    if ((ipt = fopen(merged_out_nm, "r")) == NULL) { //open merged values file
        printf("TECdisplay_navigator: error - could not open merged input file. aborting...\n");
        abort();
    }
    
    wt_source wt = {0};                        //wt source sequence
    basemap bmap = {0};                        //basemap for storing variable base reference sequence
    char * cnstnt_indels = NULL;               //storage for constant indels string
    constraints cons[MAX_CONSTRAINTS] = {{0}}; //constraint parameters
    int cons_cnt = 0;                          //number of constraints in constraints file
    char x_cons_nm[MAX_NAME+3] = {0};          //cons_nm with an 'x' in front to indicate exclusion
    
    parse_reference(fp_cons, &bmap, &wt, &cnstnt_indels, 1); //construct basemap from reference sequence
    cons_cnt = parse_constraints(fp_cons, &cons[0], &bmap, cnstnt_indels); //parse and set constraints
    
    if (!exclude) {
        filter_values(ipt, &cons[0], cons_cnt, &bmap, out_dir_nm, nonstandard, out_prefix); //filter values for matches to constraints
    } else {
        snprintf(x_cons_nm, MAX_NAME+2, "x%s", cons_nm);
        exclude_matches(ipt, &cons[0], cons_cnt, x_cons_nm, &bmap, out_dir_nm, nonstandard, out_prefix); //exclude constraint matches
    }
    
    /* close merged values file */
    if (fclose(ipt) == EOF) {
        printf("TECdisplay_navigator: error - error occurred when closing merged input file. Aborting program...\n");
        abort();
    }
    
    return 1;
}














