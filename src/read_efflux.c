

#include "biort.h"

void ReadEfflux(const char dir[], rttbl_struct *rttbl, chemtbl_struct chemtbl[], kintbl_struct kintbl[])
{
    char cmdstr[MAXSTRING];
    char fn[MAXSTRING];
    int lno = 0;
    int i;
    char temp_str[MAXSTRING];
    FILE *fp;
    sprintf(fn, "input/%s/cini_gas.txt", dir);
    fp = fopen(fn, "r");

    FindLine(fp, "SOIL_EFFLUX", &lno, fn);
    rttbl->num_gas = CountLines(fp, cmdstr, 1, "STREAM_EVASION");
    fclose(fp);
    fp = fopen(fn, "r");

    FindLine(fp, "SOIL_EFFLUX", &lno, fn);
    // printf("Num gas: %d\n", rttbl->num_gas);

    for (i = 0; i < rttbl->num_gas; i++)
    {
        NextLine(fp, cmdstr, &lno);
        sscanf(cmdstr, "%s", temp_str);
        // printf("cmdstr: %s\n", cmdstr);

        for (int j = 0; j < rttbl->num_min; j++)
        {
            if (strstr(chemtbl[j + rttbl->num_stc - rttbl->num_min].name, temp_str) != NULL)
            {
                printf("Some kind of int: %i\n", sscanf(cmdstr, "%*s %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf", &kintbl[j].atmos_conc, &kintbl[j].D_soil, &kintbl[j].q10, &kintbl[j].sw_thld, &kintbl[j].sw_exp));
                if (sscanf(cmdstr, "%*s %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf", &kintbl[j].atmos_conc, &kintbl[j].D_soil, &kintbl[j].q10, &kintbl[j].sw_thld, &kintbl[j].sw_exp) != 5)
                {
                    biort_printf(VL_ERROR, "Error reading gas information in %s near Line %d.\n", fn, lno);
                    exit(EXIT_FAILURE);
                }
            }
        }
    }

    FindLine(fp, "STREAM_EVASION", &lno, fn);

    for (i = 0; i < rttbl->num_gas; i++)
    {
        NextLine(fp, cmdstr, &lno);
        sscanf(cmdstr, "%s", temp_str);
        // printf("cmdstr: %s\n", cmdstr);

        for (int j = 0; j < rttbl->num_min; j++)
        {
            if (strstr(chemtbl[j + rttbl->num_stc - rttbl->num_min].name, temp_str) != NULL)
            {
                printf("Some kind of int: %i\n", sscanf(cmdstr, "%*s %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf", &kintbl[j].atmos_conc, &kintbl[j].k_stream, &kintbl[j].K_henry, &kintbl[j].q10, &kintbl[j].sw_thld, &kintbl[j].sw_exp));
                if (sscanf(cmdstr, "%*s %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf", &kintbl[j].atmos_conc, &kintbl[j].k_stream, &kintbl[j].K_henry, &kintbl[j].q10, &kintbl[j].Q_thld, &kintbl[j].Q_exp) != 6)
                {
                    biort_printf(VL_ERROR, "Error reading gas information in %s near Line %d.\n", fn, lno);
                    exit(EXIT_FAILURE);
                }
            }
        }
    }
}
