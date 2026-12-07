//
//  set_anchor_pt.c
//  
//
//  Created by Eric Strobel on 12/7/26.
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../global/global_defs.h"
#include "../../../global/global_structs.h"

#include "../../../utils/debug.h"

#include "../../TECdisplay_mapper_defs.h"
#include "../../TECdisplay_mapper_structs.h"

#include "set_anchor_pt.h"

/* set_anchor_pt: identify location of anchor sequence within read, set 5' send pointers to start of
 sequence in both the read (end5p) and quality score (qscore5p) strings */
char * set_anchor_pt(char * read, char * qscore, char ** end5p, char ** qscore5p, int anchor_type)
{
    extern int debug;  //flag to turn on debug mode
    
    int i = 0; //general purpose index
    
    //anchor variables
    char SC1_anchor[15]  = "GGCCTTCGGGCCAA";  //structure cassette 1 sequence; anchor for finding RNA 5' end
    char PRA1_anchor[15] = "GTGATAATGGTTGC";  //PRA1 fragment ahead of TSS; anchor for finding RNA 5' end
    char * anchor2use = NULL;                 //pointer to the anchor to use
    char * anchor_pt = NULL;                  //pointer to the location of the anchor sequence
    
    //set the anchor to be used
    switch (anchor_type) {
        case SC1_ANCHOR:  anchor2use = SC1_anchor;  break;
        case PRA1_ANCHOR: anchor2use = PRA1_anchor; break;
        default:
            printf("set_anchor_pt: error - unrecognized anchor type. aborting...\n");
            abort();
            break;
    }
    
    int anchor_len = strlen(anchor2use); //length of anchor sequence
    uint64_t offset = 0;                 //offset to start of end5p in read_rc, used to set qscore pointer
    
    if ((anchor_pt = strstr(read, anchor2use)) != NULL) {
        *end5p = anchor_pt + anchor_len; //the target RNA 5' end is the nt that follows the anchor sequence
        offset = (uint64_t)(&(*end5p)[0]) - (uint64_t)(&read[0]); //determine end5p offset from read_rc[0]
        *qscore5p = &qscore[offset];     //set pointer to start of target RNA qscore
        
        if (debug) {
            printf(">target RNA substring identification\n");
            //printf("merged read input:\n%s\n%s\n\n", read[LINE2], read[LINE4]);
            //printf("merged read revcomp:\n%s\n%s\n\n", read_rc, qscore_rev);
            printf("anchor:\t%s\n", anchor_pt);
            printf("5p end:\t");
            for (i = 0; i < anchor_len; i++) { putchar(' ');}
            printf("%s\n", *end5p);
            printf("qscore:\t");
            for (i = 0; i < anchor_len; i++) { putchar(' ');}
            printf("%s\n\n", *qscore5p);
        }
    }

    return anchor_pt; //return pointer to anchor or NULL if search failed
}
