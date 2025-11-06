#include "biort.h"


void SurfaceReaction(int kstep, int nsub,int ctrl_sfreaction, double stepsize, const double steps[], const chemtbl_struct chemtbl[],
    const kintbl_struct kintbl[], const rttbl_struct *rttbl, subcatch_struct subcatch[])
{
    int             ksub;
    int             kspc;
    double          satn;
    double          temp;
    double          substep;
    double          depth;
    double          porosity;
    double          Zw;
    
    
    for (ksub = 0; ksub < nsub; ksub++)
    {
        if (subcatch[ksub].ws[kstep][SURFACE] > 0.0 & ctrl_sfreaction == 1)
        {
            
            for (kspc = 0; kspc < rttbl->num_spc; kspc++)
            {
                subcatch[ksub].chms[STREAM].tot_mol[kspc] -= subcatch[ksub].chms[SURFACE].tot_conc[kspc] * subcatch[ksub].q[kstep][Q0];
                subcatch[ksub].chms[SURFACE].tot_mol[kspc] = subcatch[ksub].chms[SURFACE].tot_conc[kspc] * subcatch[ksub].q[kstep][Q0];
                
            }

            
            temp = subcatch[ksub].tmp[kstep];
            porosity=1;
            depth=subcatch[ksub].d_surface;//subcatch[ksub].ws[kstep][SURFACE];
            satn= subcatch[ksub].ws[kstep][SURFACE] / (porosity*depth); // updated 2025-10-22, previously 1.
            Zw=0;
            // printf("beginning sf reaction Temp: %f, porosity: %f, depth: %f, satn: %f\n", temp, porosity, depth, satn);
            
            
            
            for (kspc = 0; kspc < MAXSPS; kspc++)
            {
                subcatch[ksub].react_rate[SURFACE][kspc] = BADVAL;   // Set reaction rate to -999
            }
            // printf("right before react control Temp: %f, porosity: %f, depth: %f, satn: %f\n", temp, porosity, depth, satn);
            
            substep = ReactControl(chemtbl, kintbl, rttbl, stepsize, porosity, depth, satn, temp, Zw,
                    subcatch[ksub].react_rate[SURFACE], &subcatch[ksub].chms[SURFACE]);
            
            if (substep < 0.0)
            {
               biort_printf(VL_NORMAL, "%f %s zone reaction failed with a substep of %.1lf s.\n",
                       steps[kstep], "SURFACE", -substep);
            }
            if (substep > 0.0)
            {
                biort_printf(VL_VERBOSE, "%f %s zone reaction passed with a minimum step of %.1lf s.\n",
                        steps[kstep], "SURFACE", substep);
            }
            
            for (kspc = 0; kspc < rttbl->num_spc; kspc++)
            {
                subcatch[ksub].chms[STREAM].tot_mol[kspc] += subcatch[ksub].chms[SURFACE].tot_conc[kspc] * subcatch[ksub].q[kstep][Q0];
                subcatch[ksub].chms[SURFACE].tot_mol[kspc] = 0.0;
                // subcatch[ksub].chms[STREAM].tot_conc[kspc] =
                //     (subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2] > 0.0) ?
                //     subcatch[ksub].chms[STREAM].tot_mol[kspc] /
                //     (subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]) : ZERO_CONC;
                subcatch[ksub].chms[STREAM].tot_conc[kspc] = subcatch[ksub].chms[STREAM].tot_mol[kspc] /
                    (subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2] + subcatch[ksub].res_stream);

            }
        } else
        {
            for (kspc = 0; kspc < MAXSPS; kspc++)
            {
                subcatch[ksub].react_rate[SURFACE][kspc] = ZERO_CONC;   // Set reaction rate to 0
            }
        }
    }
        

}


void StreamReaction(int kstep, int nsub,int ctrl_streamreaction, double stepsize, const double steps[], const chemtbl_struct chemtbl[],
    const kintbl_struct kintbl[], const rttbl_struct *rttbl, subcatch_struct subcatch[])
{
    int             ksub;
    int             kspc;
    double          satn;
    double          temp;
    double          substep;
    double          depth;
    double          porosity;
    double          Zw;
    
    // initial modifications made, double check that they are correct!
    for (ksub = 0; ksub < nsub; ksub++)
    {
        
        if (ctrl_streamreaction == 1)
        {
            // printf("\n________________________STREAM REACTIONS BLOCK_______________________\n");
            
            
            temp = subcatch[ksub].tmp[kstep];
            porosity=1.0;
            depth=subcatch[ksub].d_stream;
            satn= subcatch[ksub].ws[kstep][STREAM] / depth; 
            Zw=0;

            
            for (kspc = 0; kspc < MAXSPS; kspc++)
            {
                subcatch[ksub].react_rate[STREAM][kspc] = BADVAL;   // Set reaction rate to -999
            }

            // for (kspc = 0; kspc < rttbl->num_min; kspc++)
            // {
            //     printf("Name: %s\n", chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name);
            //     printf("    kspc %i: Total moles before stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_mol[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: Total conc before stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_conc[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: Primary conc before stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].prim_conc[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: React rate before reaction block: %f\n", kspc, subcatch[ksub].react_rate[STREAM][kspc]);

            // }
            
            substep = ReactControl(chemtbl, kintbl, rttbl, stepsize, porosity, depth, satn, temp, Zw,
                    subcatch[ksub].react_rate[STREAM], &subcatch[ksub].chms[STREAM]);

            
            // for (int kspc = 0; kspc < rttbl->num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
            //     if ((result1 != NULL) & (kstep < 5)) {
            //         printf("Post reactcontrol:\n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Step %i tot conc stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i prim conc stream: %f\n", kstep, subcatch[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }

            

            if (substep < 0.0)
            {
                biort_printf(VL_NORMAL, "%f %s zone reaction failed with a substep of %.1lf s.\n",
                       steps[kstep], "STREAM", -substep);
            }
            if (substep > 0.0)
            {
                biort_printf(VL_VERBOSE, "%f %s zone reaction passed with a minimum step of %.1lf s.\n",
                        steps[kstep], "STREAM", substep);
            }

            // for (kspc = 0; kspc < rttbl->num_min; kspc++)
            // {
            //     printf("Name: %s\n", chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name);
            //     printf("    kspc %i: Total moles after stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_mol[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: Total conc after stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_conc[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: Primary conc after stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].prim_conc[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: React rate after reaction block: %f\n", kspc, subcatch[ksub].react_rate[STREAM][kspc]);

            // }
            
            for (kspc = 0; kspc < rttbl->num_spc; kspc++)
            {
                
                subcatch[ksub].chms[STREAM].tot_conc[kspc] = subcatch[ksub].chms[STREAM].tot_mol[kspc] /
                    (subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2] + subcatch[ksub].res_stream);

                
            }

            // printf("Post updating total concentration:\n");
            // for (int kspc = 0; kspc < rttbl->num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
            //     if (result1 != NULL) {
            //         printf("Name: %s\n", chemtbl[kspc].name);
            //         printf("    Step %i tot conc stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i prim conc stream: %f\n", kstep, subcatch[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }


            // for (kspc = 0; kspc < rttbl->num_min; kspc++)
            // {
            //     printf("Name: %s\n", chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name);
            //     printf("\n    kspc %i: Total moles after updating conc: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_mol[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: Total conc  after updating conc: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_conc[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: Primary conc  after updating conc: %f\n", kspc, subcatch[ksub].chms[STREAM].prim_conc[kspc + rttbl->num_stc - rttbl->num_min]);
            //     printf("    kspc %i: React rate after updating conc: %f\n", kspc, subcatch[ksub].react_rate[STREAM][kspc + rttbl->num_stc - rttbl->num_min]);

            // }
            // printf("_____________END OF STREAM REACTIONS BLOCK________________________\n");
        } else {
            for (kspc = 0; kspc < MAXSPS; kspc++)
            {
                // printf("Here\n");
                subcatch[ksub].react_rate[STREAM][kspc] = ZERO_CONC;   // Set reaction rate to 0
            }
        }
        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            // printf("_____Now fixing stream concentrations by removing moles in streamflow...____\n");
            // if ((kspc == 1) & (print)) {
            //     printf("kspc %i: Total moles after rxn after fixing conc: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_mol[kspc]);
            //     printf("kspc %i: Total conc after rxn after fixing conc: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_conc[kspc]);
            //     printf("kspc %i: Primary conc after rxn after fixing conc: %f\n", kspc, subcatch[ksub].chms[STREAM].prim_conc[kspc]);
            //     printf("kspc %i: Total streamflow: %f\n", kspc, (subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]));
            //     printf("kspc %i: Passive water storage: %f\n", kspc, subcatch[ksub].res_stream);
            //     printf("kspc %i: Total moles in streamflow: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_conc[kspc] * (subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]));
                
            // }
            subcatch[ksub].chms[STREAM].tot_mol[kspc] -= subcatch[ksub].chms[STREAM].tot_conc[kspc] * (subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]) ;
            // if ((kspc == 1) & (print)) {
            //     printf("kspc %i: Total moles after streamflow exits: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_mol[kspc]);
            
            // }
            // printf("_____Done fixing...____\n");
            
        }
        
    }
        

}

void Diffusion(const char dir[], int kstep, int nsub,int ctrl_soil_diffusion, int ctrl_stream_diffusion, double stepsize, const double steps[], const chemtbl_struct chemtbl[],
    const kintbl_struct kintbl[], const rttbl_struct *rttbl, subcatch_struct subcatch[])
{
    // double D_soil; 
    // double k_stream;
    int i;

    for (int ksub = 0; ksub < nsub; ksub++) {
        if (ctrl_soil_diffusion == 1) {

            for (i = 0; i < rttbl->num_min; i++)
            {
 
                char *gas1 = strstr(chemtbl[i + rttbl->num_stc - rttbl->num_min].name, "(*g)");
                char *gas2 = strstr(chemtbl[i + rttbl->num_stc - rttbl->num_min].name, "(g)");
                if ( (gas1 != NULL) | (gas2 != NULL) ){
                    // printf("\n____________________SOIL DIFFUSION BLOCK_______________\n");
                    // double atmos_conc = 0.000427 ;
                    
                    // double soil_conc = (subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]*chemtbl[i + rttbl->num_stc - rttbl->num_min].molar_vol / 1000) * 1e6;
                    printf("volume fraction: %f\n", subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]*chemtbl[i + rttbl->num_stc - rttbl->num_min].molar_vol / 1000);
                    printf("Soil conc: %f\n", soil_conc);
                    printf("Atmos conc: %f\n",  kintbl[i].atmos_conc);
                    printf("Before: %s\n", chemtbl[i + rttbl->num_stc - rttbl->num_min].name);
                    printf("total conc %f\n", subcatch[ksub].chms[UZ].tot_conc[i + rttbl->num_stc - rttbl->num_min]);
                    printf("primary conc %f\n", subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]);
                    printf("tot mol %f\n\n", subcatch[ksub].chms[UZ].tot_mol[i + rttbl->num_stc - rttbl->num_min]);
                    printf("Diffused out: %f\n",  kintbl[i].D_soil *(soil_conc - kintbl[i].atmos_conc));

                    double atmospheric_pressure = 1.013 * 10e5; // Pascals
                    double soil_pressure = atmospheric_pressure; // check
                    double R = 8.314; // J/mol*K
                    double atmos_T =  subcatch[ksub].tmp[kstep] + 273.15;// Kelvin
                    double soil_T = 283.15; // Kelvin
                    
                    double soil_conc = ((subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]*chemtbl[i + rttbl->num_stc - rttbl->num_min].molar_vol / 1000) * atmospheric_pressure ) / (R*soil_T);
                    double atmos_conc = ((kintbl[i].atmos_conc / 1e6) * atmospheric_pressure ) / (R*atmos_T);


                    subcatch[ksub].chms[UZ].tot_mol[i + rttbl->num_stc - rttbl->num_min] -= kintbl[i].D_soil *(soil_conc - atmos_conc)* stepsize;
                    
                    printf("After: %s\n", chemtbl[i + rttbl->num_stc - rttbl->num_min].name);
                    printf("total conc %f\n", subcatch[ksub].chms[UZ].tot_conc[i + rttbl->num_stc - rttbl->num_min]);
                    printf("primary conc %f\n", subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]);
                    printf("tot mol %f\n", subcatch[ksub].chms[UZ].tot_mol[i + rttbl->num_stc - rttbl->num_min]);
                    printf("____________________END SOIL DIFFUSION BLOCK_______________\n");
                }
            }
        }

        if (ctrl_soil_diffusion == 1) {
            for (i = 0; i < rttbl->num_min; i++)
            {
 
                char *gas1 = strstr(chemtbl[i + rttbl->num_stc - rttbl->num_min].name, "(*g)");
                char *gas2 = strstr(chemtbl[i + rttbl->num_stc - rttbl->num_min].name, "(g)");
                if ( (gas1 != NULL) | (gas2 != NULL) ){
                    // printf("\n____________________SOIL DIFFUSION BLOCK_______________\n");
                    // double atmos_conc = 0.000427 ;
                    // printf("volume fraction: %f\n", subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]*chemtbl[i + rttbl->num_stc - rttbl->num_min].molar_vol / 1000);
                    // printf("Soil conc: %f\n", soil_conc);
                    // printf("Atmos conc: %f\n",  kintbl[i].atmos_conc);
                    // printf("Before: %s\n", chemtbl[i + rttbl->num_stc - rttbl->num_min].name);
                    // printf("total conc %f\n", subcatch[ksub].chms[UZ].tot_conc[i + rttbl->num_stc - rttbl->num_min]);
                    // printf("primary conc %f\n", subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]);
                    // printf("tot mol %f\n\n", subcatch[ksub].chms[UZ].tot_mol[i + rttbl->num_stc - rttbl->num_min]);
                    // printf("Diffused out: %f\n",  kintbl[i].D_soil *(soil_conc - kintbl[i].atmos_conc));
                    // atmos_conc 
                    double atmospheric_pressure = 1.013 * 10e5; // Pascals
                    double soil_pressure = atmospheric_pressure; // check
                    double R = 8.314; // J/mol*K
                    double atmos_T =  subcatch[ksub].tmp[kstep] + 273.15;// Kelvin
                    double soil_T = 283.15; // Kelvin
                    double stream_conc = ((subcatch[ksub].chms[STREAM].prim_conc[i + rttbl->num_stc - rttbl->num_min]*chemtbl[i + rttbl->num_stc - rttbl->num_min].molar_vol / 1000) * atmospheric_pressure ) / (R*soil_T);
                    double atmos_conc = (kintbl[i].atmos_conc * atmospheric_pressure ) / (R*atmos_T);

                    subcatch[ksub].chms[UZ].tot_mol[i + rttbl->num_stc - rttbl->num_min] -= kintbl[i].k_stream *(stream_conc - atmos_conc)* stepsize;
                    
                    // printf("After: %s\n", chemtbl[i + rttbl->num_stc - rttbl->num_min].name);
                    // printf("total conc %f\n", subcatch[ksub].chms[UZ].tot_conc[i + rttbl->num_stc - rttbl->num_min]);
                    // printf("primary conc %f\n", subcatch[ksub].chms[UZ].prim_conc[i + rttbl->num_stc - rttbl->num_min]);
                    // printf("tot mol %f\n", subcatch[ksub].chms[UZ].tot_mol[i + rttbl->num_stc - rttbl->num_min]);
                    // printf("____________________END SOIL DIFFUSION BLOCK_______________\n");
                }
            }
        }
    }
    

    return;
}


void Reaction(int kstep, int nsub, double stepsize, const double steps[], const chemtbl_struct chemtbl[],
    const kintbl_struct kintbl[], const rttbl_struct *rttbl, subcatch_struct subcatch[])
{
    int             ksub;
    int             kzone;
    int             kspc;
    double          satn;
    double          temp;
    double          substep;
    double          depth;
    double          porosity;
    double          Zw;
    const int       NZONES = 2;   // 2021-05-14
    // printf("Step: %i\n", kstep);
    for (ksub = 0; ksub < nsub; ksub++)
    {
        //ftemp = SoilTempFactor(rttbl->q10, subcatch[ksub].tmp[kstep]);
        temp = subcatch[ksub].tmp[kstep];

        for (kzone = UZ; kzone < UZ + NZONES; kzone++)   // 2021-05-14
        {
            // printf("    Zone: %i\n", kzone);
            // for (kspc = 0; kspc < MAXSPS; kspc++)
            // {
            //     if (kspc == 1) {
            //     printf("\n    kspc %i: Total moles in zone %i before reactions: %f\n", kspc, kzone, subcatch[ksub].chms[kzone].tot_mol[kspc]);
            //     printf("    kspc %i: Total conc in zone %i before reactions: %f\n", kspc, kzone, subcatch[ksub].chms[kzone].tot_conc[kspc]);
            //     printf("    kspc %i: Primary conc in zone %i before reactions: %f\n", kspc, kzone, subcatch[ksub].chms[kzone].prim_conc[kspc]);
            //     printf("    kspc %i: React rate in zone %i before reaction block: %f\n", kspc, kzone, subcatch[ksub].react_rate[kzone][kspc]);
            
            //     }
            // }
            // printf("\n");
            switch (kzone)
            {
                //case SURFACE:   // 2021-05-14
                //    depth = subcatch[ksub].d_surface;
                //    porosity = subcatch[ksub].porosity_surface;
                //    break;
                case UZ:
                    depth = subcatch[ksub].d_uz;
                    porosity = subcatch[ksub].porosity_uz;
                    Zw = depth - (subcatch[ksub].ws[kstep][UZ]/porosity);
                    break;
                case LZ:
                    depth = subcatch[ksub].d_lz;
                    porosity = subcatch[ksub].porosity_lz;
                    Zw = depth - (subcatch[ksub].ws[kstep][LZ]/porosity);
                    break;
            }

            for (kspc = 0; kspc < MAXSPS; kspc++)
            {
                subcatch[ksub].react_rate[kzone][kspc] = BADVAL;   // Set reaction rate to -999
            }


            satn = subcatch[ksub].ws[kstep][kzone] / (depth * porosity);  // add porosity for saturation calculation

            satn = MIN(satn, 1.0);

            //biort_printf(VL_NORMAL, "%d %d %s zone reaction has saturation of %.1lf s.\n",
            //              steps[kstep],kzone, satn);

            if (satn > 1.0E-2)
            {
                
                substep = ReactControl(chemtbl, kintbl, rttbl, stepsize, porosity, depth, satn, temp, Zw,
                    subcatch[ksub].react_rate[kzone], &subcatch[ksub].chms[kzone]);

                if (substep < 0.0)
                {
                   if (kzone == SURFACE)   // 2021-05-14
                    {
                        biort_printf(VL_NORMAL, "%d %s zone reaction failed with a substep of %.1lf s.\n",
                          steps[kstep], "SURFACE", -substep);
                    } else {
                        biort_printf(VL_NORMAL, "%d %s zone reaction failed with a substep of %.1lf s.\n",
                          steps[kstep], (kzone == UZ) ? "Upper" : "Lower", -substep);
                    }
                }
                if (substep > 0.0)
                {
                    if (kzone == SURFACE)   // 2021-05-14
                    {
                      biort_printf(VL_VERBOSE, "%d %s zone reaction passed with a minimum step of %.1lf s.\n",
                        steps[kstep], "SURFACE", substep);
                    } else {
                      biort_printf(VL_VERBOSE, "%d %s zone reaction passed with a minimum step of %.1lf s.\n",
                        steps[kstep], (kzone == UZ) ? "Upper" : "Lower", substep);
                    }
                }
            }

            // for (kspc = 0; kspc < MAXSPS; kspc++)
            // {
            //     if (kspc == 1) {
            //     printf("\n    kspc %i: Total moles in zone %i after reactions: %f\n", kspc, kzone, subcatch[ksub].chms[kzone].tot_mol[kspc]);
            //     printf("    kspc %i: Total conc in zone %i after reactions: %f\n", kspc, kzone, subcatch[ksub].chms[kzone].tot_conc[kspc]);
            //     printf("    kspc %i: Primary conc in zone %i after reactions: %f\n", kspc, kzone, subcatch[ksub].chms[kzone].prim_conc[kspc]);
            //     printf("    kspc %i: React rate in zone %i after reaction block: %f\n", kspc, kzone, subcatch[ksub].react_rate[kzone][kspc]);
            
            //     }
            // }
        }
    }
}

int SolveReact(double stepsize, const chemtbl_struct chemtbl[], const kintbl_struct kintbl[], const rttbl_struct *rttbl,
    double satn, double temp, double porosity, double Zw, chmstate_struct *chms)
{
    int             i, j, k;
    int             kmonod, kinhib;
    int             control;
    int             min_pos;
    int             pivot_flg;
    double          monodterm = 1.0, inhibterm = 1.0;
    double          residue[MAXSPS];
    double          residue_t[MAXSPS];
    double          tmpconc[MAXSPS];
    double          tot_conc[MAXSPS];
    double          area[MAXSPS];
    double          ftemp[MAXSPS];
    double          fsw[MAXSPS];
    double          fzw[MAXSPS];
    double          gamma[MAXSPS];
    double          rate_pre[MAXSPS];
    double          iap[MAXSPS];
    double          dependency[MAXSPS];
    double          rate_spe[MAXSPS];
    double          rate_spet[MAXSPS];
    double          tmpval;
    double          inv_sat;
    double          imat;
    double          iroot;
    double          temp_keq;
    double          adh;
    double          bdh;
    double          bdt;
    double          max_error;
    double          tot_cec;
    realtype      **jcb;
    sunindextype    p[MAXSPS];
    realtype        x[MAXSPS];
    const int       SUFEFF = 1;
    const double    TMPPRB = 1.0E-2;
    const double    TMPPRB_INV = 1.0 / TMPPRB;

    inv_sat = 1.0 / satn;//inv_sat(L of porous space/L of water)= 1/sat(L of water/L of porous space)

    
    for (i = 0; i < rttbl->num_min; i++)
    {
        //area(m2/L of porous media) = ssa(m2/g of min) * mineral_conc(mol of min/L of porous media) * molar_mass(g of min/mol of min)
        area[i] = chms->ssa[i + rttbl->num_stc - rttbl->num_min] *
            chms->prim_conc[i + rttbl->num_stc - rttbl->num_min] *
            chemtbl[i + rttbl->num_stc - rttbl->num_min].molar_mass;
        ftemp[i] = SoilTempFactor(chms->q10[i + rttbl->num_stc - rttbl->num_min], temp);
        fzw[i] = WTDepthFactor(Zw, chms->n_alpha[i + rttbl->num_stc - rttbl->num_min]);
    }

    if (SUFEFF)
    {
        if (satn < 1.0)
        {
            for (i = 0; i < rttbl->num_min; i++)
            {
                fsw[i] = SoilMoistFactor(satn, chms->sw_thld[i + rttbl->num_stc - rttbl->num_min],chms->sw_exp[i + rttbl->num_stc - rttbl->num_min]);
            }
        }
        if (satn == 1.0)
        {
            for (i = 0; i < rttbl->num_min; i++)
            {
                fsw[i]= 1.0;
            }
        }
    }   // Lichtner's 2 third law if SUF_EFF is turned on

    for (i = 0; i < rttbl->num_stc; i++)
    {
        rate_spe[i] = 0.0;
    }

    // printf("Number mineral kinetic reactions: %i, number aqueous kinetic reactions: %i\n", rttbl->num_mkr, rttbl->num_akr);
    for (i = 0; i < rttbl->num_mkr + rttbl->num_akr; i++)
    {
        min_pos = kintbl[i].position - rttbl->num_stc + rttbl->num_min;
        // printf("In this lewp\n");

        if (kintbl[i].type == TST)
        {
            iap[i] = 0.0;
            for (j = 0; j < rttbl->num_stc; j++)
            {
                iap[i] += log10(chms->prim_actv[j]) * rttbl->dep_kin[i][j];
            }
            iap[i] = pow(10, iap[i]);

            temp_keq = pow(10, rttbl->keq_kin[i]);

            dependency[i] = 1.0;
            for (k = 0; k < kintbl[i].ndep; k++)
            {
                dependency[i] *= pow(chms->prim_actv[kintbl[i].dep_index[k]], kintbl[i].dep_power[k]);
            }
            // printf("1 - iap / keq : %f\n", (1.0 - iap[i] / temp_keq));
            // printf("area: %f\n", area[min_pos]); // and something wrong here
            // printf("rate: %f\n", pow(10, kintbl[i].rate));
            // printf("climate dependencies: %f\n", ftemp[min_pos] * fsw[min_pos] * fzw[min_pos]); // something wrong here
            // printf("dependency: %f\n", dependency[i]);

            // printf()

            // Calculate the predicted rate depending on the type of rate law
            //   rate_pre: rate per reaction (mol L-1 porous media s-1)
            //   area: m2 of min/ L of porous media
            //   rate: mol/m2 of min/s6
            //   dependency: dimensionless
            rate_pre[i] = area[min_pos] * pow(10, kintbl[i].rate) * dependency[i] * (1.0 - iap[i] / temp_keq) * ftemp[min_pos] * fsw[min_pos] * fzw[min_pos];
            // printf("predicted rate: %f\n",  rate_pre[i]);
        }
        else if (kintbl[i].type == MONOD)
        {
            monodterm = 1.0;    // re-set for new species
            inhibterm = 1.0;    //re-set for new species

            // Calculate rate
            for (kmonod = 0; kmonod < kintbl[i].nmonod; kmonod++)
            {
                monodterm *= chms->prim_conc[kintbl[i].monod_index[kmonod]] /
                    (chms->prim_conc[kintbl[i].monod_index[kmonod]] + kintbl[i].monod_para[kmonod]);
            }

            for (kinhib = 0; kinhib < kintbl[i].ninhib; kinhib++)
            {
                inhibterm *= kintbl[i].inhib_para[kinhib] /
                    (kintbl[i].inhib_para[kinhib] + chms->prim_conc[kintbl[i].inhib_index[kinhib]]);
            }

            // Based on CrunchTope
            rate_pre[i] = area[min_pos] * pow(10, kintbl[i].rate) * monodterm * inhibterm * ftemp[min_pos] * fsw[min_pos] * fzw[min_pos];
        }

        for (j = 0; j < rttbl->num_stc; j++)
        {
            rate_spe[j] += rate_pre[i] * rttbl->dep_kin[i][j];
        }
    }


    for (i = 0; i < rttbl->num_mkr + rttbl->num_akr; i++)
    {
        min_pos = kintbl[i].position - rttbl->num_stc + rttbl->num_min;

        if (rate_pre[i] < 0.0)
        {
            // Mineral cutoff when mineral is disappearing
            area[min_pos] = (chms->prim_conc[kintbl[i].position] < 1.0E-8) ? 0.0 : area[min_pos];
        }
    }


    for (i = 0; i < rttbl->num_spc; i++)
    {
        // Aqueous species, saturation term for aqueous volume
        // rate(mol/m2 water/s)= rate(mol/m2 pm/s)*inv_sat(L of porous space/L of water)/porosity(L of porous space/L of pm)
        rate_spe[i] *= (chemtbl[i].itype == AQUEOUS) ? (inv_sat/porosity) : 1.0;
    }


    jcb = newDenseMat(rttbl->num_stc - rttbl->num_min, rttbl->num_stc - rttbl->num_min);

    adh = rttbl->adh;
    bdh = rttbl->bdh;
    bdt = rttbl->bdt;

    tot_cec = 0.0;
    imat = 0;

    for (i = 0; i < rttbl->num_stc + rttbl->num_ssc; i++)
    {
        tmpconc[i] = (i < rttbl->num_stc) ? log10(chms->prim_conc[i]) : log10(chms->sec_conc[i - rttbl->num_stc]);

        tot_cec += (chemtbl[i].itype == CATION_ECHG) ? pow(10, tmpconc[i]) : 0.0;

        imat += 0.5 * pow(10, tmpconc[i]) * chemtbl[i].charge * chemtbl[i].charge;
    }
    iroot = sqrt(imat);

    for (i = 0; i < rttbl->num_stc + rttbl->num_ssc; i++)
    {
        switch (chemtbl[i].itype)
        {
            case AQUEOUS:
                gamma[i] = (-adh * chemtbl[i].charge * chemtbl[i].charge * iroot) /
                    (1.0 + bdh * chemtbl[i].size_fac * iroot) + bdt * imat;
                break;
            case ADSORPTION:
                gamma[i] = log10(satn);
                break;
            case CATION_ECHG:
                gamma[i] = -log10(tot_cec);
                break;
            case MINERAL:
                gamma[i] = -tmpconc[i];
                break;
        }
    }


    control = 0;
    max_error = 0.0;
    do
    {
        for (i = 0; i < rttbl->num_ssc; i++)
        {
            tmpval = 0.0;
            for (j = 0; j < rttbl->num_sdc; j++)
            {
                tmpval += (tmpconc[j] + gamma[j]) * rttbl->dep_mtx[i][j];
            }
            tmpval -= rttbl->keq[i] + gamma[i + rttbl->num_stc];
            tmpconc[i + rttbl->num_stc] = tmpval;
        }


        for (j = 0; j < rttbl->num_stc; j++)
        {
            rate_spet[j] = 0.0;
        }

        for (i = 0; i < rttbl->num_mkr + rttbl->num_akr; i++)
        {
            min_pos = kintbl[i].position - rttbl->num_stc + rttbl->num_min;

            if (kintbl[i].type == TST)
            {
                iap[i] = 0.0;
                for (j = 0; j < rttbl->num_stc; j++)
                {
                    iap[i] += (chemtbl[j].itype != MINERAL) ? (tmpconc[j] + gamma[j]) * rttbl->dep_kin[i][j] : 0.0;
                }
                iap[i] = pow(10, iap[i]);
                temp_keq = pow(10, rttbl->keq_kin[i]);


#if NOT_YET_IMPLEMENTED
                if (iap[i] < temp_keq)
                {
                    rct_drct[i] = 1.0;
                }
                else if (iap[i] > temp_keq)
                {
                    rct_drct[i] = -1.0;
                }
                else
                {
                    rct_drct[i] = 0.0;
                }
#endif

                dependency[i] = 0.0;
                for (k = 0; k < kintbl[i].ndep; k++)
                {
                    dependency[i] += (tmpconc[kintbl[i].dep_index[k]] +
                        gamma[kintbl[i].dep_index[k]]) * kintbl[i].dep_power[k];
                }
                dependency[i] = pow(10, dependency[i]);

                // Calculate predicted rate depending on type of rate law
                // rate_pre: in mol / L water / s
                // area: m2/L water
                // rate: mol/m2/s
                // dependency: dimensionless
                rate_pre[i] = area[min_pos] * pow(10, kintbl[i].rate) * dependency[i] * (1.0 - (iap[i] / temp_keq)) * ftemp[min_pos] * fsw[min_pos] * fzw[min_pos];
            }
            
            else if (kintbl[i].type == MONOD)
            {

                monodterm = 1.0;
                inhibterm = 1.0;

                // Calculate rate
                for (kmonod = 0; kmonod < kintbl[i].nmonod; kmonod++)
                {
                    monodterm *= chms->prim_conc[kintbl[i].monod_index[kmonod]] /
                        (chms->prim_conc[kintbl[i].monod_index[kmonod]] +
                        kintbl[i].monod_para[kmonod]);
                }

                for (kinhib = 0; kinhib < kintbl[i].ninhib; kinhib++)
                {
                    inhibterm *= kintbl[i].inhib_para[kinhib] / (kintbl[i].inhib_para[kinhib] +
                        chms->prim_conc[kintbl[i].inhib_index[kinhib]]);
                }

                // Based on CrunchTope
                rate_pre[i] = area[min_pos] * pow(10, kintbl[i].rate) * monodterm * inhibterm * ftemp[min_pos] * fsw[min_pos] * fzw[min_pos];
            }

            for (j = 0; j < rttbl->num_stc; j++)
            {
                rate_spet[j] += rate_pre[i] * rttbl->dep_kin[i][j];
            }
            // Adjust the unit of the calculated rate. Note that for mineral, the unit of rate and the unit of
            // concentration are mol/L porous media. For the aqueous species, the unit of the rate and the unit of the
            // concentration are mol/L pm and mol/L water respectively.
        }

        for (i = 0; i < rttbl->num_spc; i++)
        {
            // rate(mol/m2 water/s)= rate(mol/m2 pm/s)*inv_sat(L of porous space/L of water)/porosity(L of porous space/L of pm)
            rate_spet[i] *= (chemtbl[i].itype == AQUEOUS) ? (inv_sat/porosity) : 1.0;
        }


        for (i = 0; i < rttbl->num_stc - rttbl->num_min; i++)
        {
            tmpval = 0.0;
            for (j = 0; j < rttbl->num_stc + rttbl->num_ssc; j++)
            {
                tmpval += rttbl->conc_contrib[i][j] * pow(10, tmpconc[j]);
            }
            tot_conc[i] = tmpval;
            residue[i] = tmpval - (chms->tot_conc[i] + (rate_spe[i] + rate_spet[i]) * stepsize * 0.5);
        }


        if (control % SKIP_JACOB == 0)
        {

            for (k = 0; k < rttbl->num_stc - rttbl->num_min; k++)
            {
                tmpconc[k] += TMPPRB;
                for (i = 0; i < rttbl->num_ssc; i++)
                {
                    tmpval = 0.0;
                    for (j = 0; j < rttbl->num_sdc; j++)
                    {
                        tmpval += (tmpconc[j] + gamma[j]) * rttbl->dep_mtx[i][j];
                    }
                    tmpval -= rttbl->keq[i] + gamma[i + rttbl->num_stc];
                    tmpconc[i + rttbl->num_stc] = tmpval;
                }
                for (i = 0; i < rttbl->num_stc - rttbl->num_min; i++)
                {
                    tmpval = 0.0;
                    for (j = 0; j < rttbl->num_stc + rttbl->num_ssc; j++)
                    {
                        tmpval += rttbl->conc_contrib[i][j] * pow(10, tmpconc[j]);
                    }
                    residue_t[i] = tmpval - (chms->tot_conc[i] + (rate_spe[i] + rate_spet[i]) * stepsize * 0.5);
                    jcb[k][i] = (residue_t[i] - residue[i]) * TMPPRB_INV;
                }
                tmpconc[k] -= TMPPRB;
            }
        }

        for (i = 0; i < rttbl->num_stc - rttbl->num_min; i++)
        {
            x[i] = -residue[i];
        }

        pivot_flg = denseGETRF(jcb, rttbl->num_stc - rttbl->num_min, rttbl->num_stc - rttbl->num_min, p);
        if (pivot_flg != 0)
        {
            destroyMat(jcb);

            return 1;
        }

        denseGETRS(jcb, rttbl->num_stc - rttbl->num_min, p, x);

        max_error = 0.0;
        for (i = 0; i < rttbl->num_stc - rttbl->num_min; i++)
        {
            if (fabs(x[i]) < 0.3)
            {
                tmpconc[i] += x[i];
            }
            else
            {
                tmpconc[i] += (x[i] < 0) ? -0.3 : 0.3;
            }

            max_error = MAX(fabs(residue[i] / tot_conc[i]), max_error);
        }

        control++;
        if (control > 10)
        {
            destroyMat(jcb);
            return 1;
        }
    } while (max_error > TOLERANCE);

    destroyMat(jcb);

    for (i = 0; i < rttbl->num_ssc; i++)
    {
        tmpval = 0.0;
        for (j = 0; j < rttbl->num_sdc; j++)
        {
            tmpval += (tmpconc[j] + gamma[j]) * rttbl->dep_mtx[i][j];
        }
        tmpval -= rttbl->keq[i] + gamma[i + rttbl->num_stc];
        tmpconc[i + rttbl->num_stc] = tmpval;
    }


    for (i = 0; i < rttbl->num_stc - rttbl->num_min; i++)
    {
        tmpval = 0.0;
        for (j = 0; j < rttbl->num_stc + rttbl->num_ssc; j++)
        {
            tmpval += rttbl->conc_contrib[i][j] * pow(10, tmpconc[j]);
        }
        tot_conc[i] = tmpval;
        residue[i] = tmpval - chms->tot_conc[i];
    }
 

    for (i = 0; i < rttbl->num_stc + rttbl->num_ssc; i++)
    {
        if (i < rttbl->num_stc)
        {
            if (chemtbl[i].itype == MINERAL)
            {
                
                chms->tot_conc[i] += (rate_spe[i] + rate_spet[i]) * stepsize * 0.5;
                chms->prim_actv[i] = 1.0;
                chms->prim_conc[i] = chms->tot_conc[i];

            }
            else
            {
                chms->prim_conc[i] = pow(10, tmpconc[i]);
                chms->prim_actv[i] = pow(10, tmpconc[i] + gamma[i]);
                chms->tot_conc[i] = tot_conc[i];
            }
        }
        else
        {
            chms->sec_conc[i - rttbl->num_stc] = pow(10, tmpconc[i]);
#if TEMP_DISABLED
            chms->s_actv[i - rttbl->num_stc] = pow(10, tmpconc[i] + gamma[i]);
#endif
        }
    }


    return 0;
}

double ReactControl(const chemtbl_struct chemtbl[], const kintbl_struct kintbl[], const rttbl_struct *rttbl,
    double stepsize, double porosity, double depth, double satn, double temp, double Zw, double react_rate[],
    chmstate_struct *chms)
{
    int             flag;
    int             kspc;
    double          substep;
    double          step_counter = 0.0;
    double          conc0[MAXSPS];
    // printf("BEGINNING REACT CONTROL Temp: %f, porosity: %f, depth: %f, satn: %f\n", temp, porosity, depth, satn);
    // Copy initial mineral concentration to array
    // printf("Before SolveReact():\n");
    // for (kspc = 0; kspc < MAXSPS; kspc++)
    // {
    //     if (kspc == 1) {
    //     printf("\n    kspc %i: Total moles: %f\n", kspc, chms->tot_mol[kspc]);
    //     printf("    kspc %i: Total conc: %f\n", kspc, chms->tot_conc[kspc]);
    //     printf("    kspc %i: Primary conc: %f\n", kspc, chms->prim_conc[kspc]);
    //     printf("    kspc %i: React rate: %f\n", kspc, react_rate[kspc]);
    
    //     }
    // }
    
    for (kspc = 0; kspc < rttbl->num_min; kspc++)
    {
        conc0[kspc] = chms->tot_conc[kspc + rttbl->num_stc - rttbl->num_min];
    }

    substep = stepsize;

    while (1.0 - step_counter / stepsize > 1.0E-10 && substep > 1.0E-30)
    {

        flag = SolveReact(substep, chemtbl, kintbl, rttbl, satn, temp, porosity, Zw, chms);

        if (flag == 0)
        {
            // Reaction passed with current step
            step_counter += substep;
        }
        else
        {
            substep *= 0.5;
        }
    }
    // printf("After SolveReact():\n");
    // for (kspc = 0; kspc < MAXSPS; kspc++)
    // {
    //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
    //     if (result1 != NULL) {
    //         printf("    kspc %i: Total moles: %f\n", kspc, chms->tot_mol[kspc]);
    //         printf("    kspc %i: Total conc: %f\n", kspc, chms->tot_conc[kspc]);
    //         printf("    kspc %i: Primary conc: %f\n", kspc, chms->prim_conc[kspc]);
    //         printf("    Volume: %f\n", chms->tot_mol[kspc] / chms->prim_conc[kspc]);
    //     }
    // }

    if (roundi(step_counter) != roundi(stepsize))   // Reactions fail
    {
        // printf("Reactions failed!\n");
        return -substep;
    }
    else    // Reactions succeed
    {
        // printf("Reactions succeeded!\n");
        // for (kspc = 0; kspc < MAXSPS; kspc++)
        // {
        //     if (kspc == 1) {
        //     printf("\n    kspc %i: Total moles: %f\n", kspc, chms->tot_mol[kspc]);
        //     printf("    kspc %i: Total conc: %f\n", kspc, chms->tot_conc[kspc]);
        //     printf("    kspc %i: Primary conc: %f\n", kspc, chms->prim_conc[kspc]);
        //     printf("    kspc %i: React rate: %f\n", kspc, react_rate[kspc]);
        
        //     }
        // }
        for (kspc = 0; kspc < rttbl->num_min; kspc++)
        {
            // Calculate reaction rate (mole/m2-pm/day) = mol/L-pm/day * mm of depth   * (1m/1000mm) * (1000L/1m3)
            react_rate[kspc] =
                (chms->tot_conc[kspc + rttbl->num_stc - rttbl->num_min] - conc0[kspc]) * depth;
            // printf("Tot conc=%f, conc0 = %f, depth = %f\n", chms->tot_conc[kspc + rttbl->num_stc - rttbl->num_min],conc0[kspc], depth );
            // printf("Subtract: %f\n", (chms->tot_conc[kspc + rttbl->num_stc - rttbl->num_min] - conc0[kspc]));
            // printf("React rate for species %i is %f\n", kspc, react_rate[kspc]);
            
        }

        // for (kspc = 0; kspc < rttbl->num_min; kspc++)
        //     {
        //         printf("    (in reactcontrol) Name: %s\n", chemtbl[kspc + rttbl->num_stc - rttbl->num_min].name);
        //         printf("    (in reactcontrol) kspc %i: Total moles after stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_mol[kspc + rttbl->num_stc - rttbl->num_min]);
        //         printf("    (in reactcontrol) kspc %i: Total conc after stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].tot_conc[kspc + rttbl->num_stc - rttbl->num_min]);
        //         printf("    (in reactcontrol) kspc %i: Primary conc after stream reactions: %f\n", kspc, subcatch[ksub].chms[STREAM].prim_conc[kspc + rttbl->num_stc - rttbl->num_min]);
        //         printf("    (in reactcontrol) kspc %i: React rate after reaction block: %f\n", kspc, subcatch[ksub].react_rate[STREAM][kspc + rttbl->num_stc - rttbl->num_min]);

        //     }

        for (kspc = 0; kspc <rttbl->num_spc; kspc++)
        {

            // printf("Temp: %f, porosity: %f, depth: %f, satn: %f\n", temp, porosity, depth, satn);
            // printf("porosity * satn * depth: %f\n", porosity * satn * depth); 
            // printf("kspc %i: Total mol / total conc = volume = %f\n", kspc, chms->tot_mol[kspc] / chms->tot_conc[kspc] );
            chms->tot_mol[kspc] = chms->tot_conc[kspc] * porosity * satn * depth; // tot_mol (moles-mm of water/L water ) =tot_conc (mol/L water) * satn * porosity * depth
        }
        // printf("After updating number of moles in ReactControl\n");
        // for (kspc = 0; kspc < MAXSPS; kspc++)
        // {
        //     if (kspc == 1) {
        //     printf("\n    kspc %i: Total moles: %f\n", kspc, chms->tot_mol[kspc]);
        //     printf("    kspc %i: Total conc: %f\n", kspc, chms->tot_conc[kspc]);
        //     printf("    kspc %i: Primary conc: %f\n", kspc, chms->prim_conc[kspc]);
        //     printf("    kspc %i: React rate: %f\n", kspc, react_rate[kspc]);
        
        //     }
        // }

        // printf("After updating tot mol():\n");
        // for (kspc = 0; kspc < MAXSPS; kspc++)
        // {
        //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
        //     if (result1 != NULL) {
        //         printf("    kspc %i: Total moles: %f\n", kspc, chms->tot_mol[kspc]);
        //         printf("    kspc %i: Total conc: %f\n", kspc, chms->tot_conc[kspc]);
        //         printf("    kspc %i: Primary conc: %f\n", kspc, chms->prim_conc[kspc]);
        //         // printf("    kspc %i: React rate: %f\n", kspc, react_rate[kspc]);
        //     }
        // }


        if (roundi(substep) != roundi(stepsize))
        {
            return substep;
        }
        else
        {
            return 0;
        }
    }

    
}

double SoilTempFactor(double q10, double stc)
{
    return pow(q10, (stc - 20.0) / 10.0);
}

double SoilMoistFactor(double satn, double sw_thld, double sw_exp)
{
    double fsw;
    fsw     =   (satn <= sw_thld) ?
                    pow(satn/sw_thld, sw_exp) : pow((1.0 - satn) / (1.0 - sw_thld), sw_exp);
    return fsw;
}

double WTDepthFactor(double Zw, double n_alpha){
    double fzw;
    fzw     =   (n_alpha==0) ? 1 : exp(-fabs(n_alpha)*pow(Zw,n_alpha/fabs(n_alpha)));
    return    fzw;
}

//   0.001840