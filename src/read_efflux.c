


#include "biort.h"

void ReadEfflux(const char dir[], int nsub, subcatch_struct sub[]){
    char            cmdstr[MAXSTRING];
    char            fn[MAXSTRING];
    int             lno = 0;
    FILE           *fp;
    sprintf(fn, "input/%s/efflux.txt", dir);
    fp = fopen(fn, "r");

    biort_printf(VL_NORMAL, "DIFFUSION PARAMETERS\n");

    NextLine(fp, cmdstr, &lno);   // 2021-05-14
    ReadParam(cmdstr, "DIFFUSION_COEFFICIENT_SOIL", 'd', fn, lno, &sub[0].D_soil);
    biort_printf(VL_NORMAL, "  SOil diffusion coefficient is %.2f FILL IN HERE!!!.\n", sub[0].D_soil);
    
    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "DIFFUSION_COEFFICIENT_STREAM", 'd', fn, lno, &sub[0].k_stream);
    biort_printf(VL_NORMAL, "  Stream diffusion coefficient is %.2f FILL IN HERE!!!.\n", sub[0].k_stream);
}