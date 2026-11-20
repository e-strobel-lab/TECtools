//
//  mask_vmt_header.h
//  
//
//  Created by Eric Strobel on 11/18/26.
//

#ifndef mask_vmt_header_h
#define mask_vmt_header_h

#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <string.h>

#include "../global/global_defs.h"

#include "../utils/io_management.h"

#include "../variant_maker/vmt_indicators.h"

#include "./TECdisplay_navigator_defs.h"
#include "./TECdisplay_navigator_structs.h"

/* mask_vmt_header: use vmt format input values file to generate values file in which
 the vmt file header is substituted with a header that is compatible with standard
 TECdisplay_navigator processing. the vmt file header is stored for use when generating
 the output file(s) */
void mask_vmt_header(values_input * vals, vmt_header_text * vmt_hdr, char * out_dir_nm);

#endif /* mask_vmt_header_h */
