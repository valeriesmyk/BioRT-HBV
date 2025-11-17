


#include "biort.h"

void ReadEfflux(const char dir[], int nsub, subcatch_struct sub[], rttbl_struct *rttbl, chemtbl_struct chemtbl[], kintbl_struct kintbl[])
{
    char            cmdstr[MAXSTRING];
    char            fn[MAXSTRING];
    int             lno = 0;
    int             i;
    char            temp_str[MAXSTRING];
    FILE            *fp;
    sprintf(fn, "input/%s/efflux.txt", dir);
    fp = fopen(fn, "r");

    FindLine(fp, "GASES", &lno, fn);
    rttbl->num_gas = CountLines(fp, cmdstr, 1, "END");

    for (i = 0; i < rttbl->num_gas; i++)
    {
        NextLine(fp, cmdstr, &lno);
        sscanf(cmdstr, "%s", temp_str);

        for (int j = 0; j < rttbl->num_min; j++) {
            if (strstr(chemtbl[j + rttbl->num_stc - rttbl->num_min].name, temp_str) != NULL) {
                if (sscanf(cmdstr, "%*s %*s %lf %*s %lf %*s %lf", &kintbl[j].atmos_conc, &kintbl[j].D_soil, &kintbl[j].k_stream, &kintbl[j].q10, &kintbl[j].sw_thld, &kintbl[j].sw_exp ) != 3)
                {
                    biort_printf(VL_ERROR, "Error reading gas information in %s near Line %d.\n", fn, lno);
                    exit(EXIT_FAILURE);
                }

            }
        }
        
    }


}