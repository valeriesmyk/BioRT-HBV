#include "biort.h"

int             verbose_mode;

int main(int argc, char *argv[])
{
    char            dir[MAXSTRING];         // name of input directory
    char            fn[MAXSTRING];          // name of output file
    char            timestr[MAXSTRING];     // time stamp
    int             nsub = 1;               // number of sub-catchments
    int             nsteps;                 // number of simulation steps
    double            *steps;                  // simulation steps
    int             nsteps_numexp;                 // number of simulation steps
    double            *steps_numexp;                  // simulation steps
    int             kstep;                  // loop index
    int             kcycle;                 // loop index
    time_t          rawtime;
    struct tm      *timestamp;
    rttbl_struct    rttbl;
    chemtbl_struct  chemtbl[MAXSPS];
    kintbl_struct   kintbl[MAXSPS];
    subcatch_struct *subcatch;
    subcatch_struct *subcatch_numexp;
    calib_struct    calib;
    ctrl_struct     ctrl;
    FILE           *fp;

    // Read command line arguments
    ParseCmdLineParam(argc, argv, dir);

    // Allocate
    subcatch = (subcatch_struct *)malloc(nsub * sizeof(subcatch_struct));
    subcatch_numexp = (subcatch_struct *)malloc(nsub * sizeof(subcatch_struct));

    calib.rate = 0.0;
    calib.xsorption = 0.0;
    calib.ssa = 1.0;

    // Read subcatchment soil parameters
    ReadSoil(dir, nsub, subcatch);

    // Read chemistry control file
    ReadChem(dir, &ctrl, &rttbl, chemtbl, kintbl);

    // Read chemistry initial conditions
    ReadCini(dir, nsub, chemtbl, &rttbl, subcatch);
    
    // Read HBV simulation steps, water states and fluxes
    ReadHbvParam(dir, nsub, subcatch);
    ReadHbvResults(dir, nsub, ctrl.step_size, &nsteps, &steps, subcatch, 0);// 

    // 2025-11-06: reading in diffusion parameters from efflux.txt
    if ((ctrl.soil_diffusion == 1) | (ctrl.stream_diffusion == 1)) {
        ReadEfflux(dir, nsub, subcatch, &rttbl, chemtbl, kintbl);
    }

    

    // Read time-series precipitation chemistry if defined in chem.txt  2021-05-20
    if (ctrl.precipchem == 1) {
        //printf("read in time-series precipitation %d", ctrl.precipchem);
        ReadPrecipChem(dir, nsub, ctrl.step_size, &nsteps, &steps, subcatch, rttbl.num_stc, chemtbl, 0);
    }


    if (ctrl.precipchem_numexp == 1){
        ctrl.recycle = ctrl.recycle - 1;
        CopyConstSubcatchProp(nsub, subcatch, subcatch_numexp);
        
        ReadHbvResults(dir, nsub, ctrl.step_size, &nsteps_numexp,  &steps_numexp, subcatch_numexp, 1);
        ReadPrecipChem(dir, nsub, ctrl.step_size, &nsteps_numexp, &steps_numexp, subcatch_numexp, rttbl.num_stc, chemtbl, 1);
    }

    // Initialize RT structures
    InitChem(dir, nsub, &calib, &ctrl, chemtbl, kintbl, &rttbl, subcatch);

    // Create output directory when necessary
    mkdir("output");

    //
    time(&rawtime);
    timestamp = localtime(&rawtime);
    strftime(timestr, 13, "%y%m%d%H%M%S", timestamp);

    // Open output file
    sprintf(fn, "output/%s_results_%s.txt", dir, timestr);
    fp = fopen(fn, "w");
    PrintHeader(fp, ctrl.transpt, &rttbl, chemtbl);

    biort_printf(VL_NORMAL, "\nHBV-BioRT %s simulation started.\n", dir);

    // Loop through forcing cycles
    for (kcycle = 0; kcycle <= ctrl.recycle; kcycle++)
    {
        // Loop through model steps to calculate reactive transport
        for (kstep = 0; kstep < nsteps; kstep++)

        {
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "SiO2(aq)");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Beginning of step %i/post-UZ/LZ reaction: \n", kstep);
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            // Transport and routing
            Transpt(kstep, nsub, chemtbl, &rttbl, &ctrl, subcatch); // 2021-05-20
            // printf("Post transport: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "SiO2(aq)");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Post transport: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            //if there is Q0 flow, and reaction in surface is activated
            // not edited yet
            SurfaceReaction(kstep, nsub, ctrl.sfreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch);
            

            // printf("Post sf reaction: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Calcite");
            //     if (result1 != NULL) {
            //         printf("Name: %s\n", chemtbl[kspc].name);
            //         printf("    Step %i tot conc stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i prim conc stream: %f\n", kstep, subcatch[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }



            // Transport changes total concentrations. Primary concentrations needs to be updated using total
            // concentrations
            UpdatePrimConc(kstep, nsub, &rttbl, &ctrl, subcatch);
            // printf("Post update prim conc: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "SiO2(aq)");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Post update prim conc: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            // 2025-10-08
            StreamReaction(kstep, nsub, ctrl.streamreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch); 
            
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "SiO2(aq)");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Post stream react: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }

            // 2025-10-15
            Diffusion(dir, kstep, nsub, ctrl.soil_diffusion, ctrl.stream_diffusion, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch);
            
            // printf("Post diffusion: \n");
           
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "HCO3");
            //     if (result1 != NULL) {
            //         printf("Name: %s\n", chemtbl[kspc].name);
            //         printf("    Step %i tot conc stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i prim conc stream: %f\n", kstep, subcatch[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }

            StreamSpeciation(kstep, nsub, chemtbl, &ctrl, &rttbl, subcatch);
            // printf("Before printing: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "SiO2(aq)");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Before printing/ post stream speciation: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            PrintDailyResults(fp, ctrl.transpt, steps[kstep], nsub, &rttbl, subcatch);

            if (ctrl.transpt == KIN_REACTION)
            {
                // In reaction mode, simulate reaction for soil, and speciation for stream
                Reaction(kstep, nsub, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch);
            }
            else
            {
                Speciation(nsub, chemtbl, &ctrl, &rttbl, subcatch);
            }
            // printf("Post second speciation or reaction: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Calcite");
            //     if (result1 != NULL) {
            //         printf("Name: %s\n", chemtbl[kspc].name);
            //         printf("    Step %i tot conc stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i prim conc stream: %f\n", kstep, subcatch[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            // printf("End of each step\n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "HCO3");
            //     if (result1 != NULL) {
            //         printf("Name: %s\n", chemtbl[kspc].name);
            //         printf("    Step %i tot conc stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i prim conc stream: %f\n", kstep, subcatch[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            // printf("\n");


        }
    }

    biort_printf(VL_NORMAL, "\nHBV-BioRT %s simulation succeeded.\n", dir);

    fclose(fp);

    if (ctrl.precipchem_numexp == 1){
        CopyInitChemSubcatch(nsub, &rttbl, subcatch, subcatch_numexp);

        //sprintf(fn, "output/%s_results_numexp.txt", dir);
        sprintf(fn, "output/%s_results_numexp_%s.txt", dir, timestr);
        fp = fopen(fn, "w");
        PrintHeader(fp, ctrl.transpt, &rttbl, chemtbl);

        biort_printf(VL_NORMAL, "\nHBV-BioRT %s numerical experiment started.\n", dir);

        for (kstep = 0; kstep < nsteps_numexp; kstep++){
            

            // printf("Total stream storage step %i: %f\n", kstep, subcatch_numexp[0].res_stream + subcatch_numexp[0].q[kstep][Q0] + subcatch_numexp[0].q[kstep][Q1] + subcatch_numexp[0].q[kstep][Q2]);

            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Beginning of numexp step: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }

            

            Transpt(kstep, nsub, chemtbl, &rttbl, &ctrl, subcatch_numexp); // 2021-05-20
            
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Post transport: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }

            //if there is Q0 flow, and reaction in surface is activated
            SurfaceReaction(kstep, nsub, ctrl.sfreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch_numexp);
            
            // Transport changes total concentrations. Primary concentrations needs to be updated using total
            // concentrations
            UpdatePrimConc(kstep, nsub, &rttbl, &ctrl, subcatch_numexp);
            
            StreamSpeciation(kstep, nsub, chemtbl, &ctrl, &rttbl, subcatch_numexp);
            // printf("Post stream speciation: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "HCO3");
            //     if (result1 != NULL) {
            //         printf("Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            // 2025-10-08
            StreamReaction(kstep, nsub, ctrl.streamreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch_numexp); 
            // printf("Post stream reaction: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Post stream reaction: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            Diffusion(dir, kstep, nsub, ctrl.soil_diffusion, ctrl.stream_diffusion, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch_numexp);
            

            // printf("Before printing: \n");
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Before printing: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }
            PrintDailyResults(fp, ctrl.transpt, steps_numexp[kstep], nsub, &rttbl, subcatch_numexp);

            if (ctrl.transpt == KIN_REACTION)
            {
                // In reaction mode, simulate reaction for soil, and speciation for stream
                Reaction(kstep, nsub, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch_numexp);
            }
            else
            {
                Speciation(nsub, chemtbl, &ctrl, &rttbl, subcatch_numexp);
            }
            
            // for (int kspc = 0; kspc < rttbl.num_stc; kspc++)
            // {
            //     char *result1 = strstr(chemtbl[kspc].name, "Ca++");
            //     if ((result1 != NULL) & (kstep < 5))  {
            //         printf("Post second speciation: \n");
            //         printf("    Name: %s\n", chemtbl[kspc].name);
            //         printf("    Numexp step %i prim conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].prim_conc[kspc]);
            //         printf("    Numexp step %i tot conc stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_conc[kspc]);
            //         printf("    Step %i tot mol stream: %f\n", kstep, subcatch_numexp[0].chms[STREAM].tot_mol[kspc]);
            //     }
            // }

        }

        biort_printf(VL_NORMAL, "\nHBV-BioRT %s numerical experiment succeeded.\n", dir);

        fclose(fp);
    }

    FreeStruct(nsub, nsteps, &steps, subcatch);
    FreeStruct(nsub, nsteps_numexp, &steps_numexp, subcatch_numexp);

    free(subcatch);
    free(subcatch_numexp);
}
