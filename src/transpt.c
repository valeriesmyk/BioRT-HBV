#include "biort.h"

// Calculates mass from transport
// To increase stability, transport is calculated using backward-in-time scheme, in which
//   d(CV) / dt = C_in * q_in - C * q_out + f
// i.e.,
//   C * V - C_0 * V_0 = C_in * Q_in - C * Q_out + F.
// Thus,
//   C = (C_in * Qin + F + C0 * V0) / (V + Q_out).

void Transpt(int step, int nsub, const chemtbl_struct *chemtbl, rttbl_struct *rttbl, const ctrl_struct *ctrl, subcatch_struct subcatch[])
{
    int ksub;
    int kspc;
    int kssc;
    double conc_temp;

    for (ksub = 0; ksub < nsub; ksub++)
    {

        // Transport for primary species
        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {

            // Precipitation
            if (ctrl->precipchem == 0) // constant precipitation chemistry mode
            {
                subcatch[ksub].chms[SNOW].tot_mol[kspc] += subcatch[ksub].prcp_conc[kspc] * subcatch[ksub].q[step][Psnow];
            }
            else if (ctrl->precipchem == 1) // time-series precipitation chemistry mode
            {
                subcatch[ksub].chms[SNOW].tot_mol[kspc] += subcatch[ksub].prcp_conc_time[step][kspc] * subcatch[ksub].q[step][Psnow];
            }

            // Temperary concentration in snow

            if (subcatch[ksub].ws[step][SNOW] + subcatch[ksub].q[step][snowmelt] == 0)
            {
                conc_temp = 0;
                subcatch[ksub].chms[SNOW].tot_mol[kspc] = 0;
            }
            else
            {
                conc_temp = subcatch[ksub].chms[SNOW].tot_mol[kspc] /
                            (subcatch[ksub].ws[step][SNOW] + subcatch[ksub].q[step][snowmelt]);

                // Recharge
                subcatch[ksub].chms[SNOW].tot_mol[kspc] -= conc_temp * subcatch[ksub].q[step][snowmelt];
            }

            if ((subcatch[ksub].q[step][snowmelt] + subcatch[ksub].q[step][Prain]) == 0)
            {
                conc_temp = ZERO_CONC;
            }

            else if (ctrl->precipchem == 0) // constant precipitation chemistry mode
            {
                subcatch[ksub].chms[UZ].tot_mol[kspc] += ((conc_temp * subcatch[ksub].q[step][snowmelt]) + (subcatch[ksub].prcp_conc[kspc] * subcatch[ksub].q[step][Prain]));
                conc_temp = ((conc_temp * subcatch[ksub].q[step][snowmelt]) + (subcatch[ksub].prcp_conc[kspc] * subcatch[ksub].q[step][Prain])) /
                            (subcatch[ksub].q[step][snowmelt] + subcatch[ksub].q[step][Prain]);
            }
            else if (ctrl->precipchem == 1) // time-series precipitation chemistry mode
            {
                subcatch[ksub].chms[UZ].tot_mol[kspc] += ((conc_temp * subcatch[ksub].q[step][snowmelt]) + (subcatch[ksub].prcp_conc_time[step][kspc] * subcatch[ksub].q[step][Prain]));
                conc_temp = ((conc_temp * subcatch[ksub].q[step][snowmelt]) + (subcatch[ksub].prcp_conc_time[step][kspc] * subcatch[ksub].q[step][Prain])) /
                            (subcatch[ksub].q[step][snowmelt] + subcatch[ksub].q[step][Prain]);
            }

            
            
            // 2026-09-25: If surface has passive water storage, mix current surface zone concentrations in passive water storage with incoming precipitation chemistry

            if (subcatch[ksub].ws[step][SURFACE] > 0.0) {
                subcatch[ksub].chms[SURFACE].tot_conc[kspc]  = ((conc_temp * subcatch[ksub].q[step][Q0]) + (subcatch[ksub].chms[SURFACE].tot_conc[kspc] * subcatch[ksub].ws[step][SURFACE] )) / (subcatch[ksub].ws[step][SURFACE] +  subcatch[ksub].q[step][Q0]);
            } else {
                subcatch[ksub].chms[SURFACE].tot_conc[kspc] = conc_temp;
            }
            

            // Q0
            subcatch[ksub].chms[UZ].tot_mol[kspc] -= conc_temp  * subcatch[ksub].q[step][Q0];

            // 2025-09-26: made Q0 add moles of solute to stream zone instead of replace previous time step's conc/moles
            subcatch[ksub].chms[STREAM].tot_mol[kspc] += subcatch[ksub].chms[SURFACE].tot_conc[kspc]  * subcatch[ksub].q[step][Q0]; //-subcatch[ksub].chms[UZ].sec_conc[kssc] * subcatch[ksub].q[step][Q0] * rttbl->conc_contrib[kspc][rttbl->num_stc+kssc];

            // Temporary concentration in UZ
            subcatch[ksub].chms[UZ].tot_conc[kspc] = subcatch[ksub].chms[UZ].tot_mol[kspc] /
                                                     (subcatch[ksub].ws[step][UZ] + subcatch[ksub].q[step][Q1] + subcatch[ksub].q[step][PERC]);
        }

        
        SolveSpeciation(chemtbl, ctrl, rttbl, 0, &subcatch[ksub].chms[UZ], "SHALLOW");

        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            // Q1
            subcatch[ksub].chms[UZ].tot_mol[kspc] -= subcatch[ksub].chms[UZ].tot_conc[kspc] * subcatch[ksub].q[step][Q1];

            subcatch[ksub].chms[STREAM].tot_mol[kspc] += subcatch[ksub].chms[UZ].tot_conc[kspc] * subcatch[ksub].q[step][Q1];

            // Percolation
            subcatch[ksub].chms[UZ].tot_mol[kspc] -= subcatch[ksub].chms[UZ].tot_conc[kspc] * subcatch[ksub].q[step][PERC];
            subcatch[ksub].chms[LZ].tot_mol[kspc] += subcatch[ksub].chms[UZ].tot_conc[kspc] * subcatch[ksub].q[step][PERC];

            if (chemtbl[kspc].mtype == MIXED_MA)
            {
                for (kssc = 0; kssc < rttbl->num_ssc; kssc++)
                {
                    if ((rttbl->conc_contrib[kspc][rttbl->num_stc + kssc] != 0) &&
                        (chemtbl[rttbl->num_stc + kssc].itype != AQUEOUS))
                    {
                        subcatch[ksub].chms[UZ].tot_mol[kspc] += subcatch[ksub].chms[UZ].sec_conc[kssc] * subcatch[ksub].q[step][Q1] * rttbl->conc_contrib[kspc][rttbl->num_stc + kssc];
                        subcatch[ksub].chms[STREAM].tot_mol[kspc] -= subcatch[ksub].chms[UZ].sec_conc[kssc] * subcatch[ksub].q[step][Q1] * rttbl->conc_contrib[kspc][rttbl->num_stc + kssc];
                        subcatch[ksub].chms[UZ].tot_mol[kspc] += subcatch[ksub].chms[UZ].sec_conc[kssc] * subcatch[ksub].q[step][PERC] * rttbl->conc_contrib[kspc][rttbl->num_stc + kssc];
                        subcatch[ksub].chms[LZ].tot_mol[kspc] -= subcatch[ksub].chms[UZ].sec_conc[kssc] * subcatch[ksub].q[step][PERC] * rttbl->conc_contrib[kspc][rttbl->num_stc + kssc];
                    }
                }
            }

            // Temporary concentration in LZ
            subcatch[ksub].chms[LZ].tot_conc[kspc] = subcatch[ksub].chms[LZ].tot_mol[kspc] /
                                                     (subcatch[ksub].ws[step][LZ] + subcatch[ksub].q[step][Q2]);
        }

        SolveSpeciation(chemtbl, ctrl, rttbl, 0, &subcatch[ksub].chms[LZ], "DEEP");

        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {
            // Q2
            subcatch[ksub].chms[LZ].tot_mol[kspc] -= subcatch[ksub].chms[LZ].tot_conc[kspc] * subcatch[ksub].q[step][Q2];

            subcatch[ksub].chms[STREAM].tot_mol[kspc] += subcatch[ksub].chms[LZ].tot_conc[kspc] * subcatch[ksub].q[step][Q2];

            if (chemtbl[kspc].mtype == MIXED_MA)
            {
                for (kssc = 0; kssc < rttbl->num_ssc; kssc++)
                {
                    if ((rttbl->conc_contrib[kspc][rttbl->num_stc + kssc] != 0) &&
                        (chemtbl[rttbl->num_stc + kssc].itype != AQUEOUS))
                    {
                        subcatch[ksub].chms[LZ].tot_mol[kspc] += subcatch[ksub].chms[LZ].sec_conc[kssc] * subcatch[ksub].q[step][Q2] * rttbl->conc_contrib[kspc][rttbl->num_stc + kssc];
                        subcatch[ksub].chms[STREAM].tot_mol[kspc] -= subcatch[ksub].chms[LZ].sec_conc[kssc] * subcatch[ksub].q[step][Q2] * rttbl->conc_contrib[kspc][rttbl->num_stc + kssc];
                    }
                }
            }

            // UPDATE CONCENTRATIONS
            subcatch[ksub].chms[SNOW].tot_conc[kspc] =
                (subcatch[ksub].ws[step][SNOW] == 0) ? ZERO_CONC : subcatch[ksub].chms[SNOW].tot_mol[kspc] / subcatch[ksub].ws[step][SNOW];
            // subcatch[ksub].chms[SURFACE].tot_conc[kspc] =
            //     (subcatch[ksub].ws[step][SNOW] == 0) ? ZERO_CONC : subcatch[ksub].chms[SURFACE].tot_mol[kspc] / subcatch[ksub].q[step][SURFACE];
            subcatch[ksub].chms[UZ].tot_conc[kspc] =
                subcatch[ksub].chms[UZ].tot_mol[kspc] / subcatch[ksub].ws[step][UZ];
            subcatch[ksub].chms[LZ].tot_conc[kspc] =
                subcatch[ksub].chms[LZ].tot_mol[kspc] / subcatch[ksub].ws[step][LZ];

            // BioRT v1 stream concentration calculation
            // subcatch[ksub].chms[STREAM].tot_conc[kspc] =
            //     (subcatch[ksub].q[step][Q0] + subcatch[ksub].q[step][Q1] + subcatch[ksub].q[step][Q2] > 0.0) ?
            //     subcatch[ksub].chms[STREAM].tot_mol[kspc] /
            //     (subcatch[ksub].q[step][Q0] + subcatch[ksub].q[step][Q1] + subcatch[ksub].q[step][Q2]) : ZERO_CONC;

            // added 2025-09-26: Calculating stream concentrations including stream passive water storage and solutes in
            // hyporheic zone
            // printf("Water storage in transport: %f\n", subcatch[ksub].q[step][Q0] + subcatch[ksub].q[step][Q1] + subcatch[ksub].q[step][Q2] + subcatch[ksub].ws[step][STREAM]);
            subcatch[ksub].chms[STREAM].tot_conc[kspc] =
                (subcatch[ksub].q[step][Q0] + subcatch[ksub].q[step][Q1] + subcatch[ksub].q[step][Q2] + subcatch[ksub].ws[step][STREAM] > 0.0) ? subcatch[ksub].chms[STREAM].tot_mol[kspc] / (subcatch[ksub].q[step][Q0] + subcatch[ksub].q[step][Q1] + subcatch[ksub].q[step][Q2] + subcatch[ksub].ws[step][STREAM]) : ZERO_CONC;
        }
    }
}

void UpdatePrimConc(int nsub, const rttbl_struct *rttbl, const ctrl_struct *ctrl, subcatch_struct subcatch[])
{
    int ksub;
    int kspc;

    for (ksub = 0; ksub < nsub; ksub++)
    {
        for (kspc = 0; kspc < rttbl->num_spc; kspc++)
        {

            subcatch[ksub].chms[SNOW].prim_conc[kspc] = subcatch[ksub].chms[SNOW].tot_conc[kspc];
            
            if (ctrl->transpt == TRANSPORT_ONLY)
            {
                subcatch[ksub].chms[UZ].prim_conc[kspc] = subcatch[ksub].chms[UZ].tot_conc[kspc];
                subcatch[ksub].chms[LZ].prim_conc[kspc] = subcatch[ksub].chms[LZ].tot_conc[kspc];
            }
            if (ctrl -> sfreaction == 0) {
                subcatch[ksub].chms[SURFACE].prim_conc[kspc] = subcatch[ksub].chms[SURFACE].tot_conc[kspc];
            }
            subcatch[ksub].chms[STREAM].prim_conc[kspc] = subcatch[ksub].chms[STREAM].tot_conc[kspc];
        }
    }
}




void StreamEfflux(int kstep, int nsub, const chemtbl_struct chemtbl[],
            const kintbl_struct kintbl[], const rttbl_struct *rttbl, subcatch_struct subcatch[], const ctrl_struct *ctrl)
{

    int i;
    int j;
    double discharge_fraction; // proportion of max allowable discharge volume, L/L
    double atmos_T;            // Atmospheric temperature, C
    double stream_conc;        // mol / m3 water
    double atmos_conc;         // mol / m3 air
    double kdt_h; 
    double dC;
    double T_dependence;
    double Q_dependence;
    double stream_area_correction;
    char aqueousString[50];
    int kspc;
    for (int ksub = 0; ksub < nsub; ksub++)
    {

        for (kspc = 0; kspc < MAXSPS; kspc++)
        {
                subcatch[ksub].efflux_rate[STREAM][kspc] = BADVAL; // Set efflux rate to -999
        }

        if ((subcatch[ksub].ws[kstep][STREAM] + subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]) > 0.0) {
                
            // iterate through all minerals
            for (i = 0; i < rttbl->num_min; i++)
            {
                // if the mineral is a gas (i.e. has a (g) or (*g) suffix), then calculate efflux
                if ((FindGas(chemtbl[i + rttbl->num_stc - rttbl->num_min].name) > 0) && (kintbl[i].D_soil > 0.0))
                {
                    // proxy for discharge volume which affects degree of stream gas diffusion - calculate in the same way as soil water saturation
                    discharge_fraction = (subcatch[ksub].ws[kstep][STREAM] + subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]) / (subcatch[ksub].d_stream * subcatch[ksub].porosity_stream);
                    atmos_T = subcatch[ksub].tmp[kstep];                                                   // current atmospheric temperature, C
                    T_dependence = SoilTempFactor(kintbl[i].q10_stream_evasion, atmos_T);                                 // Q10 temperature dependence
                    Q_dependence = SoilMoistFactor(discharge_fraction, kintbl[i].Q_thld_efflux, kintbl[i].Q_exp_efflux); // Stream saturation dependency
                    stream_area_correction = StreamAreaFactor(subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2], kintbl[i].area_alpha, kintbl[i].area_beta) / kintbl[i].catchment_area;
                    // printf("k_stream: %f, Stream area correction: %f, corrected_k: %f\n", kintbl[i].k_stream , stream_area_correction, kintbl[i].k_stream * stream_area_correction);
                    
                    
                    
                    // find aqueous form of the gas, populate aqueousString with this name
                    // e.g. CO2(*g) --> CO2(aq)
                    // e.g. CH4(g) --> CH4(aq)
                    AqueousEquivalent(chemtbl[i + rttbl->num_stc - rttbl->num_min].name, aqueousString);
                    // try to find aqueous equivalent in the list of primary and secondary species
                    if (FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) < 0)
                    {
                        biort_printf(VL_ERROR, "Error finding %s, the aqueous equivalent of gas species, cannot calculate rate of %s gas diffusion in stream\n", aqueousString, chemtbl[i + rttbl->num_stc - rttbl->num_min].name);
                        exit(EXIT_FAILURE);
                    }

                    // find stream concentration
                    // in a different location if the aqueous species is a secondary species or primary species
                    if (FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) >= rttbl->num_stc)
                    {
                        stream_conc = subcatch[ksub].chms[STREAM].sec_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) - rttbl->num_stc]; // mol / L
                    }
                    else
                    {
                        stream_conc = subcatch[ksub].chms[STREAM].prim_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)]; // mol / L
                    }
                    // find atmospheric concentration of the gas (ppm), convert to units of mol/L using Henry's Law constant
                    // ppm / 1e6 * atmospheric concentration of the gas ( 1 atm) * Henry's law constant for the gas (at 25 C)
                    atmos_conc = (kintbl[i].atmos_conc / 1e6) * kintbl[i].K_henry;

                    // convert concentration of aqueous species from mol/L to mol/m3
                    stream_conc = stream_conc * 1000;
                    atmos_conc = atmos_conc * 1000;


                    // Fick's Law of diffusion
                    // rate of gas efflux = k (gas transfer velocity (m/timestep))) * dC (mol/m3)  * f(T) * f(Q) = [mol m-2 timestep-1]
                    // k (m / timestep)
                    // C (mol / m3)
                    
                    // then dC * V / dt =  −k * (C − C_atmos)
                    // dC/dt = −(k/h)·(C − C_atmos), where h is the depth of water (m), aka volume of water in stream zone normalized to catchment area
                    // use exact solution to  to calculate dC and the efflux rate
                    // u = C - C_atmos, where C_atmos a constant so du/dt = dC/dt
                    // du/dt = -(k/h) * u
                    // du/u = -(k/h)dt
                    // ln(u) = -(k/h)t + x, where x is a constant
                    // u = exp(x) * exp(-kt/h)
                    // use condition that at t = 0, u = u0
                    // u = u0 * exp(-kt/h)
                    // So C_new = C_atmos + (C_old - C_atmos) * exp( -kt/h), where k = k · f(T) · f(Q)
                    // C_new = C_atmos + (C_old − C_atmos)·exp(−k · f(T) · f(Q) ·Δt / h)
                    // dC = (C_old − C_atmos)·(1 − exp(− k · f(T) · f(Q) ·Δt / h))


                    // calculate − k · f(T) · f(Q) ·Δt / h)
                    kdt_h = (kintbl[i].k_stream * stream_area_correction * Q_dependence * T_dependence) / ((subcatch[ksub].ws[kstep][STREAM] + subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]) / 1000.0);   // dimensionless per step
                    // Substitute into equation to derive ΔC, C_old - C_new, the number of moles lost. Where positive = moles lost, negative = moles gained
                    // // dC = (C_old − C_eq)·(1 − e^(−kp · f(T) · f(Q) ·Δt / h))
                    dC = (stream_conc -  atmos_conc) * (1.0 - exp(-1*kdt_h));          // mol/m3 lost (negative = invasion)
                    // Multiply concentration change by depth of water to obtain flux rate
                    subcatch[ksub].efflux_rate[STREAM][i]  = dC * ((subcatch[ksub].ws[kstep][STREAM] + subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]) / 1000.0);               // mol m-2 step-1, equals moles removed

                    // if the aqueous species is a secondary species, we need to update the total concentration of all of the
                    // primary species that it contributes to.
                    if (FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) >= rttbl->num_stc)
                    {
                        // iterate through all primary species
                        for (j = 0; j < rttbl->num_stc - rttbl->num_min; j++)
                        {
                            // if the secondary species contributes to the primary species:
                            if (rttbl->conc_contrib[j][FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] != 0)
                            {
                                // Subtract total concentration lost to efflux * stoichiometric contribution to primary species total concentration
                        
                                subcatch[ksub].chms[STREAM].tot_conc[j] -= ((dC / 1000) * rttbl->conc_contrib[j][FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)]);
                                // Set primary species concentration to low value if it dips below zero.
                                if (subcatch[ksub].chms[STREAM].tot_conc[j] < 0.0)
                                {
                                    printf("Soil efflux rate of %s too high at time step %i.\n",  chemtbl[i + rttbl->num_stc - rttbl->num_min].name, kstep);
                                    subcatch[ksub].chms[STREAM].tot_conc[j] = 1e-10;
                                }
                                // Calculate total stream concentration by dividing total moles by total water volume in the stream
                                // at each timestep total volume is Q0+Q1+Q2+passive stream storage
                                subcatch[ksub].chms[STREAM].tot_mol[j] = subcatch[ksub].chms[STREAM].tot_conc[j] * (subcatch[ksub].ws[kstep][STREAM] + subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]);
                            }
                            
                            
                        }
                    }


                    else
                    {
                        // if the aqueous gas is a primary species, simply subtract total concentration lost directly.
                        subcatch[ksub].chms[STREAM].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] -= (dC / 1000);
                        if (subcatch[ksub].chms[STREAM].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] < 0.0)
                        {
                            printf("Soil efflux rate of %s too high at time step %i.\n",  chemtbl[i + rttbl->num_stc - rttbl->num_min].name, kstep);

                            subcatch[ksub].chms[STREAM].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] = 1e-10;
                        }
                        subcatch[ksub].chms[STREAM].tot_mol[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] = subcatch[ksub].chms[STREAM].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] * (subcatch[ksub].ws[kstep][STREAM] + subcatch[ksub].q[kstep][Q0] + subcatch[ksub].q[kstep][Q1] + subcatch[ksub].q[kstep][Q2]);
                    }
                    // Speciate to obtain updated concentrations of all primary and secondary species.
                    SolveSpeciation(chemtbl, ctrl, rttbl, 0, &subcatch[ksub].chms[STREAM], "STREAM");

                }
            }
        }
    }
    return;
}





void SoilEfflux(int kstep, int nsub, const chemtbl_struct chemtbl[],
            const kintbl_struct kintbl[], const rttbl_struct *rttbl, subcatch_struct subcatch[], const ctrl_struct *ctrl)
{

    int i;
    int j;
    double satn;               // soil water saturation, L/L
    double atmos_T;            // Atmospheric temperature, C
    double soil_conc;          // mol / m3 water
    double atmos_conc;         // mol / m3 air
    double dC;
    double kp;
    double kp_h_m;
    double diffusion_length;
    double water_depth;
    double T_dependence;
    double Sw_dependence;
    char aqueousString[50];
    int kspc;

    for (int ksub = 0; ksub < nsub; ksub++)
    {

        for (kspc = 0; kspc < MAXSPS; kspc++)
        {
            subcatch[ksub].efflux_rate[UZ][kspc] = BADVAL; // Set reaction rate to -999
        }

        // iterate through all minerals
        for (i = 0; i < rttbl->num_min; i++)
        {
            // if any of the minerals are a gas (i.e. has a (g) or (*g) suffix), then calculate efflux
            if ((FindGas(chemtbl[i + rttbl->num_stc - rttbl->num_min].name) > 0) && (kintbl[i].D_soil > 0.0))
            {

                satn = subcatch[ksub].ws[kstep][UZ] / (subcatch[ksub].d_uz * subcatch[ksub].porosity_uz); // water saturation
                atmos_T = subcatch[ksub].tmp[kstep];                                                      // current atmospheric temperature, C
                T_dependence = SoilTempFactor(kintbl[i].q10_soil_efflux, atmos_T);                                    // Q10 temperature dependence
                Sw_dependence = SoilMoistFactor(satn, kintbl[i].sw_thld_efflux, kintbl[i].sw_exp_efflux);               // Soil saturation dependency
                
                // printf("SW dependence: %f, satn: %f\n", Sw_dependence, satn);
                
                // find aqueous form of the gas, populate aqueousString with this name
                // e.g. CO2(*g) --> CO2(aq)
                // e.g. CH4(g) --> CH4(aq)
                AqueousEquivalent(chemtbl[i + rttbl->num_stc - rttbl->num_min].name, aqueousString);

                // try to find aqueous equivalent in the list of primary and secondary species
                if (FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) < 0)
                {
                    biort_printf(VL_ERROR, "Error finding %s, the aqueous equivalent of gas species. Cannot calculate rate of %s gas effluxes in upper zone\n", aqueousString, chemtbl[i + rttbl->num_stc - rttbl->num_min].name);
                    exit(EXIT_FAILURE);
                }

                // find stream concentration
                // in a different location if the aqueous species is a secondary species or primary species
                if (FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) >= rttbl->num_stc)
                {
                    soil_conc = subcatch[ksub].chms[UZ].sec_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) - rttbl->num_stc]; // mol / L
                }
                else
                {
                    soil_conc = subcatch[ksub].chms[UZ].prim_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)]; // mol / L
                }
                // find atmospheric concentration of the gas (ppm), convert to units of mol/L using Henry's Law constant
                // ppm / 1e6 * atmospheric concentration of the gas ( 1 atm) * Henry's law constant for the gas (at 25 C)
                atmos_conc = (kintbl[i].atmos_conc / 1e6) * kintbl[i].K_henry;

                // convert concentration of aqueous species from mol/L to mol/m3
                soil_conc = soil_conc * 1000;
                atmos_conc = atmos_conc * 1000;

                

                diffusion_length = subcatch[ksub].d_uz / 1000;
                
                // If there is snow on the ground, add snow storage to total length of diffusion path
                if (subcatch[ksub].ws[kstep][SNOW] > 0.0) {
                    diffusion_length += (subcatch[ksub].ws[kstep][SNOW] / 1000);
                }
                // total water storage in UZ
                water_depth = subcatch[ksub].ws[kstep][UZ] / 1000;
                // printf("Q10_soil_efflux: %f\n", kintbl[i].q10_soil_efflux);
                // printf("SW_exp, SW_threshold: %f\n", kintbl[i].sw_thld_efflux, sw_exp_efflux);
                // printf("water depth UZ: %f, divided by 1000: %f\n", subcatch[ksub].ws[kstep][UZ] , water_depth);
                // printf("depth UZ: %f, diffusion_length: %f\n", subcatch[ksub].d_uz, diffusion_length);
             
                // Fick's Law of diffusion
                // rate of gas efflux = D (diffusion coefficient) * (dC  / dz) * f(T) * f(Sw) = [mol m-1 timestep-1]
                // D (m^2 / timestep)
                // C (mol / m3)


        
                // use exact solution to dC/dt = −(kp/h)·(C − C_atmos) to calculate dC and the efflux rate
                // where kp is D normalized by diffusion length and h is the depth of water (m), aka amount of water in soil zone.
                // C_new = C_atmos + (C_old − C_atmos)·exp(−kp · f(T) · f(Sw) ·Δt / h)
                // dC = (C_old − C_atmos)·(1 − exp(− kp · f(T) · f(Sw) ·Δt / h))

                // calculate kp (D normalized by diffusion length)
                kp = (kintbl[i].D_soil / diffusion_length) * Sw_dependence * T_dependence; // m/step
                // printf("D_soil: %f, SW_dep:%f, T_dep: %f, kp: %f\n", kintbl[i].D_soil, Sw_dependence, T_dependence, kp);
                // calculate kp · f(T) · f(Sw) ·Δt / h
                kp_h_m = kp / water_depth;   // dimensionless / step

                // dC = (C_old − C_eq)·(1 − e^(−kp · f(T) · f(Sw) ·Δt / h))
                dC = (soil_conc - atmos_conc) * (1.0 - exp(-kp_h_m));    // mol/m3 lost (negative = invasion)
                

 
                // Multiply concentration change by depth of water to obtain flux (= moles removed per m2)
                subcatch[ksub].efflux_rate[UZ][i] = dC * water_depth; // mol m-2 step-1

                // if (kstep < 10) {
                //     printf("kp_h_m: %f, e^-kp_h_m: %f,  (1.0 - exp(-kp_h_m) : %f, gradient: %f,  dC: %f, water depth: %f, satn: %f, efflux rate: %f\n", -kp_h_m, exp(-kp_h_m), (1-exp(-kp_h_m)), (soil_conc - atmos_conc), dC, water_depth, satn, subcatch[ksub].efflux_rate[UZ][i]);
                // }

                // if the aqueous species is a secondary species, we need to update the total concentration of all of the
                // primary species that it contributes to.
                if (FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl) >= rttbl->num_stc)
                {
                    // iterate through all primary species
                    for (j = 0; j < rttbl->num_stc - rttbl->num_min; j++)
                    {

                        // if the secondary species contributes to the primary species:
                        if (rttbl->conc_contrib[j][FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] != 0)
                        {
                            // Subtract total concentration lost to efflux * stoichiometric contribution to primary species total concentration
                            // Here, the efflux rate is implicitly multiplied by 1 timestep unit (d)
                    
                            subcatch[ksub].chms[UZ].tot_conc[j] -= (dC / 1000) * rttbl->conc_contrib[j][FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)];
                            
                            // Set primary species concentration to low value if it dips below zero.
                            if (subcatch[ksub].chms[UZ].tot_conc[j] < 0.0)
                            {
                                printf("Soil efflux rate of %s too high at time step %i.\n",  chemtbl[i + rttbl->num_stc - rttbl->num_min].name, kstep);
                                subcatch[ksub].chms[UZ].tot_conc[j] = 1e-10;
                            }
                            // Calculate total UZ concentration by dividing total moles by total water storage in the UZ
                            subcatch[ksub].chms[UZ].tot_mol[j] = subcatch[ksub].chms[UZ].tot_conc[j] * (subcatch[ksub].ws[kstep][UZ]);
                        }
                    }
                }
                else
                {
                    // if the aqueous gas is a primary species, simply subtract total moles lost directly.
                    subcatch[ksub].chms[UZ].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] -= (dC / 1000);
                    if (subcatch[ksub].chms[UZ].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] < 0.0)
                    {
                        printf("Soil efflux rate of %s too high at time step %i.\n",  chemtbl[i + rttbl->num_stc - rttbl->num_min].name, kstep);

                        subcatch[ksub].chms[UZ].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] = 1e-10;
                    }
                    subcatch[ksub].chms[UZ].tot_mol[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] = subcatch[ksub].chms[UZ].tot_conc[FindChem(aqueousString, rttbl->num_stc + rttbl->num_ssc, chemtbl)] * subcatch[ksub].ws[kstep][UZ];
                }
                // Speciate to obtain updated concentrations of all primary and secondary species.
                SolveSpeciation(chemtbl, ctrl, rttbl, 0, &subcatch[ksub].chms[UZ], "SHALLOW");
            }
            
        }
        
    }

    return;
}

void AqueousEquivalent(const char *input, char *output)
{
    const char *start = input;

    // Add opening quote
    *output++ = '\'';

    // Skip leading quote if present
    if (*start == '\'')
    {
        start++;
    }

    // Skip leading backslash if present
    if (*start == '\\')
    {
        start++;
    }

    // Find first '('
    const char *paren = strchr(start, '(');

    size_t len;

    if (paren != NULL)
    {
        len = paren - start;
    }
    else
    {
        len = strlen(start);
    }

    // Copy chemical formula
    strncpy(output, start, len);
    output += len;

    // Add "(aq)"
    strcpy(output, "(aq)\'");
}
