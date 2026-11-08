

#include "biort.h"

void ReadEfflux(const char dir[], rttbl_struct *rttbl, chemtbl_struct chemtbl[], kintbl_struct kintbl[], int soil_efflux, int stream_efflux)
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

    for (int z = 0; z < rttbl->num_min; z++) 
    { 
        kintbl[z].D_soil = 0.0;
        kintbl[z].k_stream = 0.0; 
    }

    for (i = 0; i < rttbl->num_gas; i++)
    {
        NextLine(fp, cmdstr, &lno);
        sscanf(cmdstr, "%s", temp_str);
        int matched = 0; // set to 1 if this listed gas matches a mineral

        for (int j = 0; j < rttbl->num_min; j++)
        {
            if (strcmp(chemtbl[j + rttbl->num_stc - rttbl->num_min].name, temp_str) == 0)
            {   

                matched = 1; // set to 1 if this listed gas matches a mineral
                if (sscanf(cmdstr, "%*s %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf", &kintbl[j].atmos_conc, &kintbl[j].D_soil,  &kintbl[j].K_henry,  &kintbl[j].q10_soil_efflux, &kintbl[j].sw_thld_efflux, &kintbl[j].sw_exp_efflux) != 6)
                {
                    biort_printf(VL_ERROR, "Error reading soil efflux information in %s near Line %d.\n", fn, lno);
                    exit(EXIT_FAILURE);
                }
            }

        }
        if ((!matched) && (soil_efflux))
        {
            biort_printf(VL_ERROR, "Error: gas \"%s\" listed under SOIL_EFFLUX in %s (Line %d) does not match any mineral name in chem.txt. Names must match exactly.\n", temp_str, fn, lno);
            exit(EXIT_FAILURE);
        }
     
    }

    FindLine(fp, "STREAM_EVASION", &lno, fn);
  
    for (i = 0; i < rttbl->num_gas; i++)
    {
        NextLine(fp, cmdstr, &lno);
        sscanf(cmdstr, "%s", temp_str);
        printf("%s\n", cmdstr);
        int matched = 0;
        for (int j = 0; j < rttbl->num_min; j++)
        {
            if (strcmp(chemtbl[j + rttbl->num_stc - rttbl->num_min].name, temp_str) == 0)
            {   
                matched = 1;
                if (sscanf(cmdstr, "%*s %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf", &kintbl[j].atmos_conc, &kintbl[j].k_stream, &kintbl[j].K_henry, &kintbl[j].q10_stream_evasion, &kintbl[j].Q_thld_efflux, &kintbl[j].Q_exp_efflux, &kintbl[j].catchment_area,  &kintbl[j].area_alpha, &kintbl[j].area_beta) != 9)
                {
                    biort_printf(VL_ERROR, "Error reading stream efflux information in %s near Line %d.\n", fn, lno);
                    exit(EXIT_FAILURE);
                }
            }
        }
        if ((!matched) && (stream_efflux))
        {
            biort_printf(VL_ERROR, "Error: gas \"%s\" listed under STREAM_EVASION in %s (Line %d) does not match any mineral name in chem.txt. Names must match exactly.\n", temp_str, fn, lno);
            exit(EXIT_FAILURE);
        }
    }
    
    fclose(fp);
}
