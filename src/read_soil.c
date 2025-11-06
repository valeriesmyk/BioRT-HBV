#include "biort.h"

void ReadSoil(const char dir[], int nsub, subcatch_struct sub[])
{
    char            cmdstr[MAXSTRING];
    char            fn[MAXSTRING];
    int             lno = 0;
    FILE           *fp;

    // READ SOIL.TXT FILE
    sprintf(fn, "input/%s/soil.txt", dir);
    fp = fopen(fn, "r");

    biort_printf(VL_NORMAL, "SOIL PARAMETERS\n");

    // NextLine(fp, cmdstr, &lno);   // 2021-05-14
    // ReadParam(cmdstr, "POROSITY_SF", 'd', fn, lno, &sub[0].porosity_surface);
    // biort_printf(VL_NORMAL, "  Surface porosity is %.2f m3 m-3.\n", sub[0].porosity_surface);



    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "POROSITY_SZ", 'd', fn, lno, &sub[0].porosity_uz);
    biort_printf(VL_NORMAL, "  Shallow zone porosity is %.2f m3 m-3.\n", sub[0].porosity_uz);

    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "POROSITY_DZ", 'd', fn, lno, &sub[0].porosity_lz);
    biort_printf(VL_NORMAL, "  Deep zone porosity is %.2f m3 m-3.\n", sub[0].porosity_lz);

    // // Added 9-22-25: Reading in stream porosity from soil.txt
    // NextLine(fp, cmdstr, &lno);
    // ReadParam(cmdstr, "POROSITY_STREAM", 'd', fn, lno, &sub[0].porosity_stream);
    // biort_printf(VL_NORMAL, "  Stream zone porosity is %.2f m3 m-3.\n", sub[0].porosity_stream);

    NextLine(fp, cmdstr, &lno);  // 2021-05-14
    ReadParam(cmdstr, "WS_PASSIVE_SF", 'd', fn, lno, &sub[0].res_surface);
    // sub[0].res_surface = MAX(sub[0].res_surface, STORAGE_MIN);
    biort_printf(VL_NORMAL, "  Surface passive water storage is %.2f mm.\n", sub[0].res_surface);

    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "WS_PASSIVE_SZ", 'd', fn, lno, &sub[0].res_uz);
    sub[0].res_uz = MAX(sub[0].res_uz, STORAGE_MIN);
    biort_printf(VL_NORMAL, "  Shallow zone passive water storage is %.2f mm.\n", sub[0].res_uz);

    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "WS_PASSIVE_DZ", 'd', fn, lno, &sub[0].res_lz);
    sub[0].res_lz = MAX(sub[0].res_lz, STORAGE_MIN);
    biort_printf(VL_NORMAL, "  Deep zone passive water storage is %.2f mm.\n", sub[0].res_lz);

    // Added 9-22-25: Reading in stream passive water storage from soil.txt
    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "WS_PASSIVE_STREAM", 'd', fn, lno, &sub[0].res_stream);
    // sub[0].res_stream = MAX(sub[0].res_stream, STORAGE_MIN);
    biort_printf(VL_NORMAL, "  Stream passive water storage is %.2f mm.\n", sub[0].res_stream);

    NextLine(fp, cmdstr, &lno);  // 2021-05-14
    ReadParam(cmdstr, "DEPTH_SF", 'd', fn, lno, &sub[0].d_surface);
    biort_printf(VL_NORMAL, "  Depth of surface zone is %.2f mm.\n", sub[0].d_surface);

    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "DEPTH_SZ", 'd', fn, lno, &sub[0].d_uz);
    biort_printf(VL_NORMAL, "  Depth of shallow zone is %.2f mm.\n", sub[0].d_uz);

    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "DEPTH_DZ", 'd', fn, lno, &sub[0].d_lz);
    biort_printf(VL_NORMAL, "  Depth of deep zone is %.2f mm.\n", sub[0].d_lz);

    NextLine(fp, cmdstr, &lno);
    ReadParam(cmdstr, "DEPTH_STREAM", 'd', fn, lno, &sub[0].d_stream);
    biort_printf(VL_NORMAL, "  Depth of stream sediment zone is %.2f mm.\n", sub[0].d_stream);


    fclose(fp);
}
