#include "biort.h"

int verbose_mode;

int main(int argc, char *argv[])
{
    char dir[MAXSTRING];     // name of input directory
    char fn[MAXSTRING];      // name of output file
    char timestr[MAXSTRING]; // time stamp
    int nsub = 1;            // number of sub-catchments
    int nsteps;              // number of simulation steps
    double *steps;           // simulation steps
    int nsteps_numexp = 0;   // number of simulation steps
    double *steps_numexp = NULL;  // simulation steps
    int kstep;               // loop index
    int kcycle;              // loop index
    time_t rawtime;
    struct tm *timestamp;
    rttbl_struct rttbl;
    chemtbl_struct chemtbl[MAXSPS];
    kintbl_struct kintbl[MAXSPS];
    subcatch_struct *subcatch;
    subcatch_struct *subcatch_numexp;
    calib_struct calib;
    ctrl_struct ctrl;
    FILE *fp;

    // Read command line arguments
    ParseCmdLineParam(argc, argv, dir);

    // Allocate
    subcatch = (subcatch_struct *)malloc(nsub * sizeof(subcatch_struct));
    subcatch_numexp = (subcatch_struct *)malloc(nsub * sizeof(subcatch_struct));

    memset(subcatch, 0, nsub * sizeof(subcatch_struct));
    memset(subcatch_numexp, 0, nsub * sizeof(subcatch_struct));

    calib.rate = 0.0;
    calib.xsorption = 0.0;
    calib.ssa = 1.0;

    // Read subcatchment soil parameters
    ReadSoil(dir, subcatch);

    // Read chemistry control file
    ReadChem(dir, &ctrl, &rttbl, chemtbl, kintbl);

    // Read chemistry initial conditions
    ReadCini(dir, chemtbl, &rttbl, subcatch);

    // Read HBV simulation steps, water states and fluxes
    ReadHbvParam(dir, nsub, subcatch);
    ReadHbvResults(dir, nsub, ctrl.step_size, &nsteps, &steps, subcatch, 0); //

    // 2025-11-06: reading in diffusion parameters from efflux.txt
    if ((ctrl.soil_efflux == 1) | (ctrl.stream_efflux == 1))
    {
        ReadEfflux(dir, &rttbl, chemtbl, kintbl, ctrl.soil_efflux, ctrl.stream_efflux);
    }

    // Read time-series precipitation chemistry if defined in chem.txt  2021-05-20
    if (ctrl.precipchem == 1)
    {
        ReadPrecipChem(dir, nsub, ctrl.step_size, &nsteps, &steps, subcatch, rttbl.num_stc, chemtbl, 0);
    }



    if (ctrl.precipchem_numexp == 1)
    {
        ctrl.recycle = ctrl.recycle - 1;
        CopyConstSubcatchProp(subcatch, subcatch_numexp);

        ReadHbvResults(dir, nsub, ctrl.step_size, &nsteps_numexp, &steps_numexp, subcatch_numexp, 1);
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
    PrintHeader(fp, ctrl.transpt, ctrl.soil_efflux, ctrl.stream_efflux, &rttbl, chemtbl);

    biort_printf(VL_NORMAL, "\nHBV-BioRT %s simulation started.\n", dir);


    // Loop through forcing cycles
    for (kcycle = 0; kcycle <= ctrl.recycle; kcycle++)
    {
        // Loop through model steps to calculate reactive transport
        for (kstep = 0; kstep < nsteps; kstep++)

        {

            // Transport and routing
            Transpt(kstep, nsub, chemtbl, &rttbl, &ctrl, subcatch); // 2021-05-20
            // if (kstep < 2) {
            //     for (int kspc = 0; kspc < rttbl.num_spc; kspc++)
            //     {
                    
            //         printf("(after transpt) At step %i: Tot conc of %s is %f\n",  kstep, chemtbl[kspc].name, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //     }
            // }
            
            

             // Transport changes total concentrations. Primary concentrations needs to be updated using total
            // concentrations
            UpdatePrimConc(nsub, &rttbl, &ctrl, subcatch);

            // if (kstep < 2) {
            //     for (int kspc = 0; kspc < rttbl.num_spc; kspc++)
            //     {
                    
            //         printf("(after update prim conc) At step %i: Tot conc of %s is %f\n",  kstep, chemtbl[kspc].name, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //     }
            // }

            // if there is Q0 flow, and reaction in surface is activated
            SurfaceReaction(kstep, nsub, ctrl.sfreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch);


            // if (kstep < 10) {
            //     for (int kspc = 0; kspc < rttbl.num_spc; kspc++)
            //     {
                    
            //         printf("(after sf react) At step %i: Tot conc of %s is %f\n",  kstep, chemtbl[kspc].name, subcatch[0].chms[UZ].tot_conc[kspc]);
            //     }
            // }
            if (ctrl.soil_efflux == EFFLUX_ON) {
                ShallowSpeciation(nsub, chemtbl, &ctrl, &rttbl, subcatch);
                SoilEfflux(kstep, nsub, chemtbl, kintbl, &rttbl, subcatch, &ctrl);
            }
            if (ctrl.stream_efflux == EFFLUX_ON) {
                StreamSpeciation(kstep, nsub, chemtbl, &ctrl, &rttbl, subcatch);
                StreamEfflux(kstep, nsub, chemtbl, kintbl, &rttbl, subcatch, &ctrl);

            } else {
                StreamSpeciation(kstep, nsub, chemtbl, &ctrl, &rttbl, subcatch);
            }

      
            // if (kstep < 10) {
            //     for (int kspc = 0; kspc < rttbl.num_spc; kspc++)
            //     {
                    
            //         printf("(after efflux) At step %i: Tot conc of %s is %f\n",  kstep, chemtbl[kspc].name, subcatch[0].chms[UZ].tot_conc[kspc]);
            //     }
            // }

            PrintDailyResults(fp, ctrl.transpt, ctrl.soil_efflux, ctrl.stream_efflux, steps[kstep], nsub, &rttbl, subcatch);

            // if (kstep < 2) {
            //     for (int kspc = 0; kspc < rttbl.num_ssc; kspc++)
            //     {
                    
            //         printf("(after efflux) At step %i: Tot conc of %s is %f\n",  kstep, chemtbl[kspc].name, subcatch[0].chms[STREAM].tot_conc[kspc]);
            //     }
            // }

            if (ctrl.transpt == KIN_REACTION)
            {
                // In reaction mode, simulate reaction for soil, and speciation for stream
                Reaction(kstep, nsub, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch);
            }
            else
            {
                Speciation(nsub, chemtbl, &ctrl, &rttbl, subcatch);
            }

            // 2025-10-08
            StreamReaction(kstep, nsub, ctrl.streamreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch);
        }
    }

    biort_printf(VL_NORMAL, "\nHBV-BioRT %s simulation succeeded.\n", dir);

    fclose(fp);

    if (ctrl.precipchem_numexp == 1)
    {
        CopyInitChemSubcatch(nsub, &rttbl, subcatch, subcatch_numexp);

        sprintf(fn, "output/%s_results_numexp_%s.txt", dir, timestr);
        fp = fopen(fn, "w");
        PrintHeader(fp, ctrl.transpt, ctrl.soil_efflux, ctrl.stream_efflux, &rttbl, chemtbl);

        biort_printf(VL_NORMAL, "\nHBV-BioRT %s numerical experiment started.\n", dir);

        for (kstep = 0; kstep < nsteps_numexp; kstep++)
        {

            
            // Transport and routing
            Transpt(kstep, nsub, chemtbl, &rttbl, &ctrl, subcatch_numexp); // 2021-05-20

             // Transport changes total concentrations. Primary concentrations needs to be updated using total
            // concentrations
            UpdatePrimConc(nsub, &rttbl, &ctrl, subcatch_numexp);

            // if there is Q0 flow, and reaction in surface is activated
            SurfaceReaction(kstep, nsub, ctrl.sfreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch_numexp);

            if (ctrl.soil_efflux == EFFLUX_ON) {

                ShallowSpeciation(nsub, chemtbl, &ctrl, &rttbl, subcatch_numexp);
                SoilEfflux(kstep, nsub, chemtbl, kintbl, &rttbl, subcatch_numexp, &ctrl);
            }
            if (ctrl.stream_efflux == EFFLUX_ON) {
                StreamSpeciation(kstep, nsub, chemtbl, &ctrl, &rttbl, subcatch_numexp);
                StreamEfflux(kstep, nsub, chemtbl, kintbl, &rttbl, subcatch_numexp, &ctrl);

            } else {
                StreamSpeciation(kstep, nsub, chemtbl, &ctrl, &rttbl, subcatch_numexp);
            }

            PrintDailyResults(fp, ctrl.transpt, ctrl.soil_efflux, ctrl.stream_efflux, steps_numexp[kstep], nsub, &rttbl, subcatch_numexp);

            if (ctrl.transpt == KIN_REACTION)
            {
                // In reaction mode, simulate reaction for soil, and speciation for stream
                Reaction(kstep, nsub, ctrl.step_size, steps_numexp, chemtbl, kintbl, &rttbl, subcatch_numexp);
            }
            else
            {
                Speciation(nsub, chemtbl, &ctrl, &rttbl, subcatch_numexp);
            }

            // 2025-10-08
            StreamReaction(kstep, nsub, ctrl.streamreaction, ctrl.step_size, steps, chemtbl, kintbl, &rttbl, subcatch_numexp);
            
        
        }

        biort_printf(VL_NORMAL, "\nHBV-BioRT %s numerical experiment succeeded.\n", dir);

        fclose(fp);
    }

    FreeStruct(nsub, nsteps, &steps, subcatch);
    FreeStruct(nsub, nsteps_numexp, &steps_numexp, subcatch_numexp);

    free(subcatch);
    free(subcatch_numexp);

}
