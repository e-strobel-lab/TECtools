//
//  set_anchor_pt.h
//  
//
//  Created by Eric Strobel on 12/7/26.
//

#ifndef set_anchor_pt_h
#define set_anchor_pt_h

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../../global/global_defs.h"
#include "../../../global/global_structs.h"

#include "../../../utils/debug.h"

#include "../../TECdisplay_mapper_defs.h"
#include "../../TECdisplay_mapper_structs.h"

#define SC1_ANCHOR  0
#define PRA1_ANCHOR 1

/* set_anchor_pt: identify location of anchor sequence within read, set 5' send pointers to start of
 sequence in both the read (end5p) and quality score (qscore5p) strings */
char * set_anchor_pt(char * read, char * qscore, char ** end5p, char ** qscore5p, int anchor_type);

#endif /* set_anchor_pt_h */
