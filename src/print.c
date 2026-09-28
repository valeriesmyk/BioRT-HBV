#include "biort.h"

void PrintHeader(FILE *fp, int transpt, int soil_efflux, int stream_efflux, const rttbl_struct *rttbl, const chemtbl_struct chemtbl[])
{
    int kspc;
    char chemn[MAXSTRING];
    char tempstr[MAXSTRING];

    // Soil concentration file header
    fprintf(fp, "%-20s", "TIME");

    if (transpt == KIN_REACTION)
    {
        for (kspc = 0; kspc < rttbl->num_spc; kspc++) // 2021-06-29
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_SNOW", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }

        // for (kspc = 0; kspc < rttbl->num_spc; kspc++) // 2021-06-29
        for (kspc = 0; kspc < rttbl->num_stc + rttbl->num_ssc; kspc++)  // 2026-09-24
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_SF", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }

        for (kspc = 0; kspc < rttbl->num_stc + rttbl->num_ssc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_SZ", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }

        for (kspc = 0; kspc < rttbl->num_stc + rttbl->num_ssc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_DZ", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }

        for (kspc = 0; kspc < rttbl->num_stc + rttbl->num_ssc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_riv", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }

        for (kspc = 0; kspc < rttbl->num_min; kspc++) // 2021-05-14
        {
            Unwrap(chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name, chemn);

            sprintf(tempstr, "%s_rate_SF", chemn);
            fprintf(fp, "\t%-30s", tempstr);
        }

        for (kspc = 0; kspc < rttbl->num_min; kspc++) // 2021-05-14
        {
            Unwrap(chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name, chemn);

            sprintf(tempstr, "%s_rate_SZ", chemn);
            fprintf(fp, "\t%-30s", tempstr);
        }

        for (kspc = 0; kspc < rttbl->num_min; kspc++)
        {
            Unwrap(chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name, chemn);

            sprintf(tempstr, "%s_rate_DZ", chemn);
            fprintf(fp, "\t%-30s", tempstr);
        }
        for (kspc = 0; kspc < rttbl->num_min; kspc++)
        {
            Unwrap(chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name, chemn);

            sprintf(tempstr, "%s_rate_riv", chemn);
            fprintf(fp, "\t%-30s", tempstr);
        }
    }
    else // In transport mode, only print primary species
    {

        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_SNOW", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }
        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_SF", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }
        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_SZ", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }
        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_DZ", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }
        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            Unwrap(chemtbl[kspc].name, chemn);

            sprintf(tempstr, "%s_riv", chemn);
            fprintf(fp, "\t%-20s", tempstr);
        }
    }
    if (soil_efflux)
    {
        for (kspc = 0; kspc < rttbl->num_min; kspc++)
        {
            Unwrap(chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name, chemn);

            sprintf(tempstr, "%s_efflux_rate_SZ", chemn);
            fprintf(fp, "\t%-30s", tempstr);
        }
    }
    if (stream_efflux)
    {
        for (kspc = 0; kspc < rttbl->num_min; kspc++)
        {
            Unwrap(chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name, chemn);

            sprintf(tempstr, "%s_efflux_rate_riv", chemn);
            fprintf(fp, "\t%-30s", tempstr);
        }
    }
    fprintf(fp, "\n");

    // UNITS
    fprintf(fp, "%-20s", "YYYYMMDD hh:mm:ss");

    if (transpt == KIN_REACTION)
    {
        for (kspc = 0; kspc <  rttbl->num_spc; kspc++) // 2021-09-27, SNOW 
        {
            fprintf(fp, "\t%-20s", "mol/L");
        }
        for (kspc = 0; kspc < 4 * (rttbl->num_stc + rttbl->num_ssc); kspc++) // SURFACE + UZ + LZ + STREAM
        {
            fprintf(fp, "\t%-20s", "mol/L");
        }
        for (kspc = 0; kspc < 4 * rttbl->num_min; kspc++) // SURFACE + UZ + LZ + STREAM
        {
            fprintf(fp, "\t%-30s", "mol/m2/delta-t");
        }
    }
    else // In transport mode, only print primary species
    {
        for (kspc = 0; kspc < 5 * rttbl->num_spc; kspc++) // 2021-06-29
        {
            fprintf(fp, "\t%-20s", "mol/L");
        }
    }

    if (soil_efflux)
    {
        for (kspc = 0; kspc < rttbl->num_min; kspc++) // UZ
        {
            fprintf(fp, "\t%-30s", "mol/m2/delta-t");
        }
    }
    if (stream_efflux)
    {
        for (kspc = 0; kspc < rttbl->num_min; kspc++) // STREAM
        {
            fprintf(fp, "\t%-30s", "mol/m2/delta-t");
        }
    }
    fprintf(fp, "\n");

    fflush(fp);
}

void PrintDailyResults(FILE *fp, int transpt, int soil_efflux, int stream_efflux, double step, int nsub, const rttbl_struct *rttbl,
                       const subcatch_struct subcatch[])
{
    int kspc;
    int ksub;
    int sec;

    sec = round((step - (int)step) * 86400.0);

    // Soil concentration file header
    fprintf(fp, "%-8d %02d:%02d:%02d", (int)step, sec / 3600, (sec % 3600) / 60, (sec % 3600) % 60);
    // fprintf(fp,"%d", (int)step);

    for (ksub = 0; ksub < nsub; ksub++)
    {

        if (transpt == KIN_REACTION)
        {

            for (kspc = 0; kspc < rttbl->num_spc; kspc++) // 2021-06-29
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[SNOW].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_stc; kspc++) // 2026-09-24
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[SURFACE].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_ssc; kspc++) // 2026-09-24
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[SURFACE].sec_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_stc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[UZ].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_ssc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[UZ].sec_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_stc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[LZ].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_ssc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[LZ].sec_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_stc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[STREAM].prim_conc[kspc]);
            }

            for (kspc = 0; kspc < rttbl->num_ssc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[STREAM].sec_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_min; kspc++) // 2021-05-14
            {
                fprintf(fp, "\t%-30.10lg", subcatch[ksub].react_rate[SURFACE][kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_min; kspc++)
            {
                fprintf(fp, "\t%-30.10lg", subcatch[ksub].react_rate[UZ][kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_min; kspc++)
            {
                fprintf(fp, "\t%-30.10lg", subcatch[ksub].react_rate[LZ][kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_min; kspc++)
            {
                fprintf(fp, "\t%-30.10lg", subcatch[ksub].react_rate[STREAM][kspc]);
            }
        }
        else // In transport mode, only print primary species
        {
            for (kspc = 0; kspc < rttbl->num_spc; kspc++) // 2021-06-29
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[SNOW].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_spc; kspc++) // 2021-06-29
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[SURFACE].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_spc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[UZ].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_spc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[LZ].prim_conc[kspc]);
            }
            for (kspc = 0; kspc < rttbl->num_spc; kspc++)
            {
                fprintf(fp, "\t%-20.10lg", subcatch[ksub].chms[STREAM].prim_conc[kspc]);
            }
        }
        if (soil_efflux)
        {
            for (kspc = 0; kspc < rttbl->num_min; kspc++)
            {
                fprintf(fp, "\t%-30.10lg", subcatch[ksub].efflux_rate[UZ][kspc]);
            }
        }
        if (stream_efflux)
        {
            for (kspc = 0; kspc < rttbl->num_min; kspc++)
            {
                fprintf(fp, "\t%-30.10lg", subcatch[ksub].efflux_rate[STREAM][kspc]);
            }
        }
    }
    fprintf(fp, "\n");

    fflush(fp);
}
