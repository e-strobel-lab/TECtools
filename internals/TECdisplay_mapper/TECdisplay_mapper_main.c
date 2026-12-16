//
//  TECDisplay_mapper_main.c
//  
//
//  Created by Eric Strobel on 6/21/22.
//

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <getopt.h>
#include <ctype.h>
#include <sys/stat.h>
#include <math.h>

#include "../global/global_defs.h"
#include "../global/global_structs.h"

#include "./TECdisplay_mapper_structs.h"
#include "./TECdisplay_mapper_defs.h"

#include "../utils/io_management.h"
#include "../utils/debug.h"

#include "../variant_maker/vmt_suffix.h"

#include "./map_reads/map_standard_TDSPLY_reads.h"
#include "./map_reads/map_barcoded_TDSPLY_reads.h"
#include "./map_reads/map_unexpected_TDSPLY_reads.h"

extern int debug;            //flag to run debug mode
extern int debug_S2B_hash;   //seq2bin_hash-specific debug flag

int set_run_mode(char * mode_arg, int * run_mode, testdata_vars * testdata);
int set_min_qscore(char * min_Qscore, char * val2set);
int check_options(int run_mode, int fq1_provided, int fq2_provided, int trgs_provided, int link_provided, int fltr_provided, fastp_params fastp_prms, int trgt_ftype, int trim_tail_set, TDSPLY_names * nm);

int main(int argc, char *argv[])
{
    extern char vmt_suffix[4]; //variant maker targets file suffix
    
    testdata_vars testdata = {0};   //structure for tracking testdata metrics
    FILE *fp_trgs = NULL;           //pointer to targets file
    int run_mode = RUN_MODE_INIT;   //run mode setting

    //variables to track option inputs
    int fq1_provided = 0;           //tracks number of read1 files provided
    int fq2_provided = 0;           //tracks number of read2 files provided
    int trgs_provided = 0;          //tracks number of targets files provided
    int link_provided = 0;          //tracks number of link files provided
    int fltr_provided = 0;          //tracks number of filter files provided
    int fastp_path_provided = 0;    //tracks number of fastp paths provided
    int min_vbase_qscore_set = 0;   //tracks if min variable base qscore was set
    int min_cbase_qscore_set = 0;   //tracks if min constant base qscore was set
    int trim_tail_set = 0;          //tracks if trim_tail was set
    int cutoff_provided = 0;        //tracks number of cutoffs provided
    
    TDSPLY_names nm = {{{0}}};                               //file and sample names
    fastp_params fastp_prms = {"fastp", FASTP_MODE_INIT, 0}; //parameters for fastp processing
    
    char min_qscore[2] = {0};     //array of quality score thresholds
    min_qscore[Q_VARIABLE] = '5'; //initialize variable base qscore threshold to 20 (ascii: 5);
    min_qscore[Q_CONSTANT] = '!'; //initialize constant base qscore threshold to  0 (ascii: !);
    
    int use_ctrg = 0; //flag to force use of compact_target structs for read mapping
    
    char * file_suffix = {0};        //pointer to file suffix
    int trgt_ftype = FILE_TYPE_INIT; //target file type
    int trim_tail = DFLT_TRIM_TAIL;  //number of bases to trim from merged read tail
    int cutoff = DFLT_CUTOFF;        //number of variants to print to filtered variant files
    
    int i = 0; //general purpose index
    
    /****** parse options using getopt_long ******/
    int c = -1;
    int option_index = 0;
    
    while (1) {
        static struct option long_options[] =
        {
            {"mode",          required_argument,  0,  'm'},  //mode
            {"read1",         required_argument,  0,  'i'},  //read 1 input
            {"read2",         required_argument,  0,  'I'},  //read 2 input
            {"targets",       required_argument,  0,  't'},  //targets file input
            {"link",          required_argument,  0,  'k'},  //link file input
            {"filters",       required_argument,  0,  'f'},  //filters for splitting data in unexpected mode
            {"standard",      no_argument,        0,  's'},  //flag that data is standard (not barcoded)
            {"barcoded",      no_argument,        0,  'b'},  //flag that data is barcoded
            {"unexpected",    no_argument,        0,  'u'},  //flag that data is unexpected (target-less)
            {"out-name",      required_argument,  0,  'o'},  //output file name
            {"fastp-path",    required_argument,  0,  'p'},  //provide path to fastp executable
            {"qual-variable", required_argument,  0,  'v'},  //min quality for variable bases
            {"qual-constant", required_argument,  0,  'c'},  //min quality for constant bases
            {"trim-tail",     required_argument,  0,  'n'},  //flag to trim n5 tail from reads in unexpected mode
            {"cutoff",        required_argument,  0,  'x'},  //max vars to print to filtered out file in unexpected mode
            {"debug",         no_argument,        0,  'd'},  //turn on debug mode
            {"limit",         required_argument,  0,  'l'},  //set limit on the number of reads to process
            {"use-ctrg",      no_argument,        0,  'z'},  //force used of compact_target structs when mapping reads
            {0, 0, 0, 0}
        };
        
        c = getopt_long(argc, argv, "m:i:I:t:k:f:sbuo:p:v:c:n:x:dl:z", long_options, &option_index);
        
        if (c == -1) {
            break;
        }
        switch (c) {
            case 0: /*printf("long option\n");*/ break;
                
            /* set run mode and, if necessary, fastp processing mode */
            case 'm':
                set_run_mode(argv[optind-1], &run_mode, &testdata);
                break;
                
            /* get read 1 input filename */
            case 'i':
                fq1_provided++;                            //count read 1 fastq files provided
                strcpy(nm.file[READ1], argv[optind-1]);    //store read 1 filename
                break;
            
                
            /* get read 2 input filename */
            case 'I':
                fq2_provided++;                            //count read 2 fastq files provided
                strcpy(nm.file[READ2], argv[optind-1]);    //store read 2 filename
                break;
            
                
            /* get targets input file */
            case 't':
                trgs_provided++;                                        //count targets files provided
                strcpy(nm.trgs, argv[optind-1]);                        //store targets filename
                file_suffix = get_sample_name(nm.trgs, nm.trgs_prefix); //get targets sample name
                
                if (!strcmp(file_suffix, vmt_suffix)) { //check and set barcoded targets file type
                    trgt_ftype = VMT_FILE;
                } else if (!strcmp(file_suffix, "fasta") || !strcmp(file_suffix, "fa")) {
                    trgt_ftype = FASTA_FILE;
                } else {
                    printf("TECdisplay_mapper: error - unrecognized targets file type (.%s). aborting...\n", file_suffix);
                    abort();
                }
                break;
            
            /* get link file name */
            case 'k':
                link_provided++;
                strcpy(nm.link, argv[optind-1]);
                break;
            
            /* get filter file name */
            case 'f':
                fltr_provided++;
                strcpy(nm.fltr, argv[optind-1]);
                break;
                
            /* set standard flag */
            case 's':
                fastp_prms.mode = TDSPLY_STD;
                break;
                
            /* set barcoded flag */
            case 'b':
                fastp_prms.mode = TDSPLY_BRCD;
                break;
                
            /* set unexpected flag */
            case 'u':
                fastp_prms.mode = TDSPLY_UNX;
                break;
                
            /* get output filename */
            case 'o':
                strcpy(nm.out_nm, argv[optind-1]);    //store output filename
                break;
                
            /* set path to fastp executable */
            case 'p':
                fastp_path_provided++;
                strcpy(fastp_prms.path, argv[optind-1]);
                break;
                
            /* set variable base qscore threshold */
            case 'v':
                if (!min_vbase_qscore_set) {
                    set_min_qscore(&min_qscore[Q_VARIABLE], argv[optind-1]);
                } else {
                    printf("main: error - more than one minimum variable base quality score was supplied. aborting...\n");
                    abort();
                }
                break;
                
            /* set constant base qscore threshold */
            case 'c':
                if (!min_cbase_qscore_set) {
                    set_min_qscore(&min_qscore[Q_CONSTANT], argv[optind-1]);
                } else {
                    printf("main: error - more than one minimum constant base quality score was supplied. aborting...\n");
                    abort();
                }
                break;
                
            /* set number of bases to trim from read tail */
            case 'n':
                if (!trim_tail_set) {
                    for (i = 0; argv[optind-1][i]; i++) {
                        if (!isdigit(argv[optind-1][i])) {
                            printf("main: error - trim-tail argument must be composed of digits. aborting...\n");
                            abort();
                        }
                    }
                    trim_tail = atoi(argv[optind-1]);
                    trim_tail_set = 1;
                    
                } else {
                    printf("main: error - trim-tail can only be set once. aborting...\n");
                    abort();
                }
                break;
            
            /* set cutoff for printing variants to filtered output file */
            case 'x':
                if (!cutoff_provided) {
                    for (i = 0; argv[optind-1][i]; i++) {
                        if (!isdigit(argv[optind-1][i])) {
                            printf("main: error - cutoff argument must be composed of digits. aborting...\n");
                            abort();
                        }
                    }
                    cutoff = atoi(argv[optind-1]);
                    cutoff_provided = 1;
                } else {
                    printf("main: error - cutoff can only be set once. aborting...\n");
                    abort();
                }
                break;
                
            /* turn on debug mode */
            case 'd':
                debug = 1;          //flag for general debug mode
                debug_S2B_hash = 1; //flag for seq2bin hash debug mode
                break;
                            
                
            /* set read processing limit */
            case 'l':
                fastp_prms.limit = atoi(argv[optind-1]);
                break;
             
            /* force use of compact_targets during read mapping */
            case 'z':
                use_ctrg = 1;
                break;
                
            default: printf("error: unrecognized option. Aborting program...\n"); abort();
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
    
    printf("min qscore for variable bases: %2d (%c)\n", min_qscore[Q_VARIABLE]-'!', min_qscore[Q_VARIABLE]);
    printf("min qscore for constant bases: %2d (%c)\n", min_qscore[Q_CONSTANT]-'!', min_qscore[Q_CONSTANT]);
        
    check_options(run_mode, fq1_provided, fq2_provided, trgs_provided, link_provided, fltr_provided, fastp_prms, trgt_ftype, trim_tail_set, &nm);
    
    //process and map reads
    //procedure depends on file type:
    //vmt files are the standard method and contain targets that are not barcoded
    //fasta files contain barcoded targets
    if (fastp_prms.mode == TDSPLY_STD) { //process and map seq reads to standard targets
        prcs_standard_TDSPLY_reads(&nm, trgt_ftype, min_qscore, fastp_prms, &testdata, run_mode, use_ctrg);
        
    } else if (fastp_prms.mode == TDSPLY_BRCD) { //map seq reads to barcoded targets
        prcs_barcoded_TDSPLY_reads(&nm, trgt_ftype, min_qscore, fastp_prms, &testdata, run_mode);
    
    } else if (fastp_prms.mode == TDSPLY_UNX) { //map unexpected seq reads
        prcs_unexpected_TDSPLY_reads(&nm, min_qscore, fastp_prms, trim_tail, cutoff);
    }
}

/* set_run_mode: set run mode using mode argument string */
int set_run_mode(char * mode_arg, int * run_mode, testdata_vars * testdata)
{
    if (!strcmp(mode_arg, "MAP_TEST_DATA")) {
        *run_mode = MAP_TEST_DATA;
        testdata->run = 1;
        return 1;
    } else if (!strcmp(mode_arg, "MAP_SEQ_READS")) {
        *run_mode = MAP_SEQ_READS;
        return 1;
    } else {
        printf("set_run_mode: error - unrecognized mode. please use MAP_SEQ_READS or MAP_TEST_DATA to indicate run mode.\n");
        abort();
    }
}

/* set_min_qscore: check that minimum qscore input is valid and set min_qscore variable */
int set_min_qscore(char * min_qscore, char * val2set)
{
    int i = 0;                 //general purpose index
    int len = strlen(val2set); //length of the input string
    int val = 0;               //value of the input string
    
    //check that val2set string is 1 or 2 characters long
    if (len < 1 || len > 2) {
        printf("set_min_qscore: error - minimum qscore input should be a value >=0 and <=41 but has a string length of %d. aborting...\n", len);
        abort();
    }
    
    //check that val2set is entirely composed of digits
    for (i = 0; i < len; i++) {
        if (!isdigit(val2set[i])) {
            printf("set_min_qscore: error - minimum qscore input should be a value >=0 and <=41 but is not solely composed of digits. aborting...\n");
            abort();
        }
    }
    
    val = atoi(val2set);       //convert input string to integer
    if (val < 0 || val > 41) { //if minimum qscore is out of the permissible range
        printf("set_min_qscore: error - minimum qscore values must be >=0 and <=41\n");
        abort();
    } else {
        *min_qscore = '!' + (char)val;
    }
    
    return 1;
}

/* check_options: check that required inputs for sequencing read mapping were provided */
int check_options(int run_mode, int fq1_provided, int fq2_provided, int trgs_provided, int link_provided, int fltr_provided, fastp_params fastp_prms, int trgt_ftype, int trim_tail_set, TDSPLY_names * nm)
{
    if (fastp_prms.mode == FASTP_MODE_INIT) {
        printf("TECdisplay_mapper_main: error - library type was not set. please set to standard (non-barcoded) using -s option or barcoded using -b option. aborting...\n");
        abort();
    }
    
    //check that only one target file was provided when running standard/barcoded modes
    if ((fastp_prms.mode == TDSPLY_STD || fastp_prms.mode == TDSPLY_BRCD) && trgs_provided != 1) {
        printf("TECdisplay_mapper_main: error - incorrect number (%d) of targets files provided. expected one targets file. aborting...\n", trgs_provided);
        abort();
    }
    
    //check that no target file was provided when running unexpected mode
    if (fastp_prms.mode == TDSPLY_UNX && trgs_provided != 0) {
        printf("TECdisplay_mapper_main: error - targets file was provided when running unexpected (target-less) mode. aborting...\n");
        abort();
    }
    
    //check that correct targets file types were provided for the mode that will be run
    if (fastp_prms.mode == TDSPLY_STD && trgt_ftype != VMT_FILE) {
        printf("TECdisplay_mapper_main: error - targets for standard TECdisplay libraries must be supplied as a vmt file generated by variant_maker. aborting...\n");
        abort();
        
    } else if (fastp_prms.mode == TDSPLY_BRCD && trgt_ftype != FASTA_FILE) {
        printf("TECdisplay_mapper_main: error - targets for barcoded TECdisplay libraries must be supplied as a fasta file. aborting...\n");
        abort();
    }
    
    //check that a link file was not provided when not running in barcoded target mode
    if (fastp_prms.mode != TDSPLY_BRCD && link_provided != 0) {
        printf("TECdisplay_mapper_main: error - a link file should only be provided when mapping barcoded TECdisplay reads. aborting...\n");
        abort();
    }
    
    //check that no more than one link file was provided
    if (fastp_prms.mode == TDSPLY_BRCD && link_provided > 1) {
        printf("TECdisplay_mapper_main: error - no more than one id link file should be provided. aborting...\n");
        abort();
    }
    
    //check that a filter file was not provided when not running in unexpected target mode
    if (fastp_prms.mode != TDSPLY_UNX && fltr_provided != 0) {
        printf("TECdisplay_mapper_main: error - a filter file should only be provided when mapping TECdisplay reads in unexpected mode. aborting...\n");
        abort();
    }
    
    //check that a single filter file was provided when running in unexpected target mode
    if (fastp_prms.mode == TDSPLY_UNX && fltr_provided != 1) {
        printf("TECdisplay_mapper_main: error - a single filter file containing at least one filter must be provided when running in unexpected (target-less) mode. the filter file should contain the names and sequence templates of any variant libraries that were used to perform the experiment that generated the data being analyzed. these filters enable variants that are exact matches to the sequence templates to be printed to separate files (in addition to a files that contains all variants and variants that do not match any filter). aborting...\n");
        abort();
    }
    
    if (run_mode == MAP_SEQ_READS) {
        
        //check that only one read1 fastq file was provided
        if (fq1_provided != 1) {
            printf("TECdisplay_mapper_main: error - incorrect number (%d) of read 1 fastq files provided\n", fq1_provided);
            abort();
        }
        
        //check that only one read2 fastq file was provided
        if (fq2_provided != 1) {
            printf("TECdisplay_mapper_main: error - incorrect number (%d) of read 2 fastq files provided\n", fq2_provided);
            abort();
        }
        
    } else if (run_mode == MAP_TEST_DATA) {
        
        //check that not mapping unexpected reads
        if (fastp_prms.mode == TDSPLY_UNX) {
            printf("TECdisplay_mapper_main: error - run mode 'MAP_TEST_DATA' is not available when data are to be mapped in unexpected (target-less) mode. aborting...");
            abort();
        }
        
        //check that no fastq files were provided
        if (fq1_provided || fq2_provided) {
            printf("TECdisplay_mapper_main: error - one or more fastq files were provided when running MAP_TEST_DATA mode. aborting...\n");
            abort();
        }
        
        //check that read processing limit was not set
        if (fastp_prms.limit) {
            printf("TECdisplay_mapper_main: error - read processing limit was set when running MAP_TEST_DATA mode. aborting...");
            abort();
        }
        
    } else {
        printf("TECdisplay_mapper_main: unrecognized run mode. aborting...\n");
        abort();
    }

    //check that the trim-tail option was provided when mapping reads in unexpected mode
    if (fastp_prms.mode == TDSPLY_UNX && !trim_tail_set) {
        printf("TECdisplay_mapper_main: error - trim-tail option was not provided when running unexpected (target-less) mode. the trim-tail option must be provided in unexpected mode. typically 5 bases (specify option '-n 5') need to be trimmed from the read tail to account for N5 at the head of read 1 (which helps with cluster identification, and is the tail of the reverse-complement of the merged read). if no bases need to be trimmed, trim-tail can be set to zero (specify option '-n 0'. values other than '5' and '0' can be provided if needed. aborting...\n");
        abort();
    }
    
    //check that trim-tail option was not set when running in a mode other than unexpected
    if (fastp_prms.mode != TDSPLY_UNX && trim_tail_set) {
        printf("TECdisplay_mapper_main: the trim-tail option should only be provided when running unexpected (target-less) mode. aborting...\n");
        abort();
    }
    
    //check that output file name prefix was provided
    if (!nm->out_nm[0]) {
        printf("TECdisplay_mapper_main: an output file name prefix must be provided. aborting...\n");
        abort();
    }
    
    return 1;
}
