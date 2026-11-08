#include "biort.h"

void ReadCini(const char dir[], const chemtbl_struct *chemtbl, rttbl_struct *rttbl,
              subcatch_struct subcatch[])
{
    char fn[MAXSTRING];
    char cmdstr[MAXSTRING];
    FILE *fp;
    int lno = 0;
    int i;
    double dummy[MAXSPS];

    sprintf(fn, "input/%s/cini.txt", dir);
    fp = fopen(fn, "r");

    // Read precipitation concentration
    FindLine(fp, "PRECIPITATION", &lno, cmdstr);
    ReadConc(fp, rttbl->num_stc, chemtbl, &lno, subcatch[0].prcp_conc, dummy, dummy, dummy, dummy, dummy, dummy);

    // Read surface concentration  2021-05-07
    FindLine(fp, "SF", &lno, cmdstr);
    ReadConc(fp, rttbl->num_stc, chemtbl, &lno, subcatch[0].chms[SURFACE].tot_conc, subcatch[0].chms[SURFACE].ssa, subcatch[0].chms[SURFACE].k_cini, subcatch[0].chms[SURFACE].q10, subcatch[0].chms[SURFACE].sw_thld, subcatch[0].chms[SURFACE].sw_exp, subcatch[0].chms[SURFACE].n_alpha);

    // Read upper zone concentration
    FindLine(fp, "SZ", &lno, cmdstr);
    ReadConc(fp, rttbl->num_stc, chemtbl, &lno, subcatch[0].chms[UZ].tot_conc, subcatch[0].chms[UZ].ssa, subcatch[0].chms[UZ].k_cini, subcatch[0].chms[UZ].q10, subcatch[0].chms[UZ].sw_thld, subcatch[0].chms[UZ].sw_exp, subcatch[0].chms[UZ].n_alpha);

    // Read lower zone concentration
    FindLine(fp, "DZ", &lno, cmdstr);
    ReadConc(fp, rttbl->num_stc, chemtbl, &lno, subcatch[0].chms[LZ].tot_conc, subcatch[0].chms[LZ].ssa, subcatch[0].chms[LZ].k_cini, subcatch[0].chms[LZ].q10, subcatch[0].chms[LZ].sw_thld, subcatch[0].chms[LZ].sw_exp, subcatch[0].chms[LZ].n_alpha);

    // Read stream zone concentration 2025-09-25
    FindLine(fp, "STREAM", &lno, cmdstr);
    ReadConc(fp, rttbl->num_stc, chemtbl, &lno, subcatch[0].chms[STREAM].tot_conc, subcatch[0].chms[STREAM].ssa, subcatch[0].chms[STREAM].k_cini, subcatch[0].chms[STREAM].q10, subcatch[0].chms[STREAM].sw_thld, subcatch[0].chms[STREAM].sw_exp, subcatch[0].chms[STREAM].n_alpha);

    // To check if UZ and LZ has same k or rate for each mineral
    for (i = 0; i < rttbl->num_min; i++)
    {
        if (subcatch[0].chms[LZ].k_cini[i + rttbl->num_stc - rttbl->num_min] != subcatch[0].chms[UZ].k_cini[i + rttbl->num_stc - rttbl->num_min])
        {
            biort_printf(VL_ERROR, "k for minerals in cini should be same in surface, stream, UZ, and LZ \n");
            exit(EXIT_FAILURE);
        }
        // added 2025-09-25
        if (subcatch[0].chms[LZ].k_cini[i + rttbl->num_stc - rttbl->num_min] != subcatch[0].chms[STREAM].k_cini[i + rttbl->num_stc - rttbl->num_min])
        {
            biort_printf(VL_ERROR, "k for minerals in cini should be same in surface, stream, UZ, and LZ \n");
            exit(EXIT_FAILURE);
        }
        if (subcatch[0].chms[LZ].k_cini[i + rttbl->num_stc - rttbl->num_min] != subcatch[0].chms[SURFACE].k_cini[i + rttbl->num_stc - rttbl->num_min])
        {
            biort_printf(VL_ERROR, "k for minerals in cini should be same in surface, stream, UZ, and LZ \n");
            exit(EXIT_FAILURE);
        }
    }
    double total_sf_volume_frac = 0.0;
    double total_uz_volume_frac = 0.0;
    double total_lz_volume_frac = 0.0;
    double total_stream_volume_frac = 0.0;
    for (i = 0; i < rttbl->num_min; i++)
    {
        total_sf_volume_frac += subcatch[0].chms[SURFACE].tot_conc[i + rttbl->num_stc - rttbl->num_min];
        total_uz_volume_frac += subcatch[0].chms[UZ].tot_conc[i + rttbl->num_stc - rttbl->num_min];
        total_lz_volume_frac += subcatch[0].chms[LZ].tot_conc[i + rttbl->num_stc - rttbl->num_min];
        total_stream_volume_frac += subcatch[0].chms[STREAM].tot_conc[i + rttbl->num_stc - rttbl->num_min];
    }
    if (total_sf_volume_frac > (1 - subcatch[0].porosity_sf))
    {
        biort_printf(VL_ERROR, "Total volume fraction of minerals in the surface zone is too large for value of porosity set.\n");
        exit(EXIT_FAILURE);
    }
    if (total_uz_volume_frac > (1 - subcatch[0].porosity_uz))
    {
        biort_printf(VL_ERROR, "Total volume fraction of minerals in the shallow zone is too large for value of porosity set.\n");
        exit(EXIT_FAILURE);
    }
    if (total_lz_volume_frac > (1 - subcatch[0].porosity_lz))
    {
        biort_printf(VL_ERROR, "Total volume fraction of minerals in the deep zone is too large for value of porosity set.\n");
        exit(EXIT_FAILURE);
    }
    if (total_stream_volume_frac > (1 - subcatch[0].porosity_stream))
    {
        biort_printf(VL_ERROR, "Total volume fraction of minerals in the stream zone is too large for value of porosity set.\n");
        exit(EXIT_FAILURE);
    }

    fclose(fp);
}

void ReadConc(FILE *fp, int num_stc, const chemtbl_struct chemtbl[], int *lno, double tot_conc[], double ssa[], double k_cini[], double q10[], double sw_thld[], double sw_exp[], double n_alpha[])
{
    char cmdstr[MAXSTRING];
    char temp_str[MAXSTRING];
    int ind;
    int convert;
    int kspc;

    for (kspc = 0; kspc < num_stc; kspc++)
    {
        NextLine(fp, cmdstr, lno);
        sscanf(cmdstr, "%s", temp_str);
        if (strcmp("pH", temp_str) == 0)
        {
            convert = 1;
        }

        ind = FindChem(temp_str, num_stc, chemtbl);
        if (ind < 0)
        {
            biort_printf(VL_ERROR, "Error finding chemical %s.\n", temp_str);
            exit(EXIT_FAILURE);
        }

        if (chemtbl[ind].itype == MINERAL)
        {
            if (sscanf(cmdstr, "%*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf %*s %lf ", &tot_conc[ind], &ssa[ind], &k_cini[ind], &q10[ind], &sw_thld[ind], &sw_exp[ind], &n_alpha[ind]) != 7)
            {
                biort_printf(VL_ERROR, "Error reading initial condition in %s at Line %d.\n", "cini.txt", *lno);
                exit(EXIT_FAILURE);
            }
        }
        else
        {
            if (sscanf(cmdstr, "%*s %lf", &tot_conc[ind]) != 1)
            {
                biort_printf(VL_ERROR, "Error reading initial condition in %s at Line %d.\n", "cini.txt", *lno);
            }
        }

        tot_conc[ind] = (strcmp(chemtbl[ind].name, "pH") == 0 && convert == 1) ? pow(10, -tot_conc[ind]) : tot_conc[ind];
    }
}
