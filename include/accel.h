#include <glib.h>
#include "presto.h"
#include "accelsearch_cmd.h"

// ACCEL_USELEN must be less than 65536 since we
// use unsigned short ints to index our arrays...
//
// #define ACCEL_USELEN 32000 // This works up to zmax=300 to use 32K FFTs
// #define ACCEL_USELEN 15660 // This works up to zmax=300 to use 16K FFTs
//   The following is probably the best bet for general use given
//   current speeds of FFTs.  However, if you only need to search up
//   to zmax < 100, dropping to 4K FFTs is a few percent faster.  SMR 131110
#define ACCEL_USELEN 7470 // This works up to zmax=300 to use 8K FFTs
// #define ACCEL_USELEN 7960 // This works up to zmax=100 to use 8K FFTs
// #define ACCEL_USELEN 3850 // This works up to zmax=100 to use 4K FFTs
// #define ACCEL_USELEN 1820 // This works up to zmax=100 to use 2K FFTs

/* Stepsize in Fourier Freq */
#define ACCEL_NUMBETWEEN 2
/* Stepsize in Fourier Freq */
#define ACCEL_DR  0.5
/* Reciprocal of ACCEL_DR */
#define ACCEL_RDR 2
/* Stepsize in Fourier F-dot */
#define ACCEL_DZ  2
/* Reciprocal of ACCEL_DZ */
#define ACCEL_RDZ 0.5
/* Stepsize in Fourier F-dot-dot */
#define ACCEL_DW 20
/* Reciprocal of ACCEL_DW */
#define ACCEL_RDW 0.05
/* Closest candidates we will accept as independent */
#define ACCEL_CLOSEST_R 15.0
/* Padding for .dat file reading so that we don't SEGFAULT */
#define ACCEL_PADDING 2000

typedef struct accelobs{
    long long N;         /* Number of data points in observation */
    long long numbins;   /* Number of spectral bins in the file */
    long long lobin;     /* Lowest spectral bin present in the file */
    long long highestbin;/* Highest spectral bin present in the file */
    int maxkernlen;      /* Maximum full width (in points, not Fourier bins) of corr kernels */
    int corr_uselen;     /* Number of good data points we will get from high-harm correlations */
    int fftlen;          /* Length of short FFTs to us in search */
    int numharmstages;   /* Number of stages of harmonic summing */
    int numz;            /* Number of f-dots searched */
    int numw;            /* Number of f-dot-dots searched */
    int numbetween;      /* Highest fourier freq resolution (2=interbin) */
    int numzap;          /* Number of birdies to zap */
    int dat_input;       /* The input file is a short time series */
    int mmap_file;       /* The file number if using MMAP */
    int inmem;           /* True if we want to keep the full f-fdot plane in RAM */
    int norm_type;       /* 0 = old-style block median, 1 = local-means power norm, 2 = none (-nonorm) */
    double dt;           /* Data sample length (s) */
    double T;            /* Total observation length */
    double rlo;          /* Minimum fourier freq to search */
    double rhi;          /* Maximum fourier freq to search */
    double dr;           /* Stepsize in fourier freq (1/numbetween) */
    double zlo;          /* Minimum fourier fdot to search */
    double zhi;          /* Maximum fourier fdot to search */
    double dz;           /* Stepsize in fourier fdot */
    double wlo;          /* Minimum fourier f-dot-dot to search */
    double whi;          /* Maximum fourier f-dot-dot to search */
    double dw;           /* Stepsize in fourier f-dot-dot */
    double baryv;        /* Average barycentric velocity during observation */
    float nph;            /* Freq 0 level if requested, 0 otherwise */
    float sigma;          /* Cutoff sigma to choose a candidate */
    float *powcut;        /* Cutoff powers to choose a cand (per harmsummed) */
    float *ffdotplane;    /* The full f-fdot-fdotdot plane if working in memory */
    double *lobins;      /* The low Fourier freq boundaries to zap (RFI) */
    double *hibins;      /* The high Fourier freq boundaries to zap (RFI) */
    long long *numindep;  /* Number of independent spectra (per harmsummed) */
    FILE *fftfile;       /* The FFT file that we are analyzing */
    FILE *workfile;      /* A text file with candidates as they are found */
    fcomplex *fft;       /* A pointer to the FFT for MMAPing or input time series */
    char *rootfilenm;    /* The root filename for associated files. */
    char *candnm;        /* The fourierprop save file for the fundamentals */
    char *accelnm;       /* The filename of the final candidates in text */
    char *workfilenm;    /* The filename of the working candidates in text */
    int use_harmonic_polishing; /* Should we force harmonics to be related */
} accelobs;

typedef struct accelcand{
    float power;         /* Summed power level (normalized) */
    float sigma;         /* Equivalent sigma based on numindep (above) */
    int numharm;         /* Number of harmonics summed */
    double r;            /* Fourier freq of first harmonic */
    double z;            /* Fourier f-dot of first harmonic */
    double w;            /* Fourier f-dot-dot of first harmonic */
    double *pows;        /* Optimized powers for the harmonics */
    double *hirs;        /* Optimized freqs for the harmonics */
    double *hizs;        /* Optimized f-dots for the harmonics */
    double *hiws;        /* Optimized f-dot-dots for the harmonics */
    rderivs *derivs;     /* An rderivs structure for each harmonic */
} accelcand;

typedef struct kernel{
    int z;               /* The fourier f-dot of the kernel */
    int w;               /* The fourier f-dot-dot of the kernel */
    int fftlen;          /* Number of complex points in the kernel */
    int numgoodbins;     /* The number of good points you can get back */
    int numbetween;      /* Fourier freq resolution (2=interbin) */
    int kern_half_width; /* Half width (bins) of the raw kernel. */
    fcomplex *data;      /* The FFTd kernel itself */
} kernel;

typedef struct subharminfo{
    int numharm;       /* The number of sub-harmonics */
    int harmnum;       /* The sub-harmonic number (fundamental = numharm) */
    int zmax;          /* The maximum Fourier f-dot for this harmonic */
    int wmax;          /* The maximum Fourier f-dot-dot for this harmonic */
    int numkern_zdim;  /* Number of kernels calculated in the z dimension */
    int numkern_wdim;  /* Number of kernels calculated in the w dimension */
    int numkern;       /* Total number of kernels in the vector */
    kernel **kern;     /* A 2D array of the kernels themselves, with dimensions of z and w */
} subharminfo;

typedef struct ffdotpows{
    long long rlo;      /* Lowest Fourier freq present */
    int zlo;            /* Lowest Fourier f-dot present */
    int wlo;            /* Lowest Fourier f-dot-dot present */
    int numrs;          /* Number of Fourier freqs present */
    int numzs;          /* Number of Fourier f-dots present */
    int numws;          /* Number of Fourier f-dot-dots present */
    float ***powers;     /* 3D Matrix of the powers */
    int *rinds;         /* Table of lookup indices for Fourier Freqs */
    unsigned short *zinds; /* Table of lookup indices for Fourier f-dots */
} ffdotpows;

typedef struct accelhit{
    float pow;          /* Summed power */
    float sig;          /* Its sigma */
    int numharm;        /* Number of harmonics summed */
    double rr, zz, ww;  /* Its r, z and w at the fundamental */
} accelhit;

/* Per-thread buffers for searching one block of the spectrum (accel_utils.c) */
typedef struct accelwork accelwork;

/* accel_utils.c */

subharminfo **create_subharminfos(accelobs *obs);
void free_subharminfos(accelobs *obs, subharminfo **shis);
void create_accelobs(accelobs *obs, infodata *idata, 
		     Cmdline *cmd, int usemmap);
GSList *sort_accelcands(GSList *list);
GSList *eliminate_harmonics(GSList *cands, int *numcands);
void optimize_accelcand(accelcand *cand, accelobs *obs);
void output_fundamentals(fourierprops *props, GSList *list, 
			 accelobs *obs, infodata *idata);
void output_harmonics(GSList *list, accelobs *obs, infodata *idata);
void free_accelcand(gpointer data, gpointer user_data);
void print_accelcand(gpointer data, gpointer user_data);
fcomplex *get_fourier_amplitudes(long long lobin, int numbins, accelobs *obs);
int block_normalized(const accelobs *obs);
void get_normalized_amplitudes(long long lobin, int numdata, accelobs *obs,
                               float *powers, fcomplex *data);
void accel_make_plans(subharminfo **shis, accelobs *obs);
void accel_free_plans(void);
accelwork *create_accelwork(subharminfo **shis, accelobs *obs);
void free_accelwork(accelwork *ws);
ffdotpows *subharm_fderivs_vol(int numharm, int harmnum,
                               double fullrlo, double fullrhi,
                               subharminfo *shi, accelobs *obs, accelwork *ws);
ffdotpows *ffdotplane_to_fund(double fullrlo, double fullrhi, subharminfo *shi,
                              accelobs *obs, accelwork *ws, int trans);
ffdotpows *copy_ffdotpows(ffdotpows *orig);
void fund_to_ffdotplane(ffdotpows *ffd, accelobs *obs);
void inmem_add_ffdotpows(ffdotpows *fundamental, accelobs *obs,
                         int numharm, int harmnum);
void fund_to_ffdotplane_trans(ffdotpows *ffd, accelobs *obs);
void inmem_add_ffdotpows_trans(ffdotpows *fundamental, accelobs *obs,
                               int numharm, int harmnum);
void free_ffdotpows(ffdotpows *ffd);
/* Most subharmonics in one harmonic-summing stage (numharm is at most 32) */
#define ACCEL_MAXSTAGESUBS 16
int subharm_row(int numharm, int harmnum, int ii, int jj,
                const subharminfo *shi, const accelobs *obs);
void search_block(const signed char *top, double fullrlo, double fullrhi,
                  subharminfo **shis, accelobs *obs, accelwork *ws);
const accelhit *take_accelhits(accelwork *ws, int *numhits);

/* accel_gpu.c */

long accel_gpu_search(GSList **cands, int gpunum, subharminfo **shis, accelobs *obs,
                      const double *starts, long numblocks, char **argv);
void list_gpus(void);

/* accelsearch.c */

void print_percent_complete(int current, int number, char *what, int reset);

/* accel_gather.c */

/* Floats of padding a subharmonic's powers need after them, since the */
/* SIMD versions of add_gathered_row() read a little past the end.    */
#define ACCEL_ROWPAD 16
typedef void (*accel_gather_fn)(float *restrict out, const float *restrict in,
                                const int *restrict rinds, int n);
void add_gathered_row(float *restrict out, const float *restrict in,
                      const int *restrict rinds, int n);
const char *accel_simd_name(void);
int accel_gather_kernels(const char **names, accel_gather_fn *fns, int maxnum);
void search_ffdotpows(ffdotpows *ffdot, int numharm, accelobs *obs, accelwork *ws,
                      const unsigned char *need);
GSList *insert_accelhits(GSList *cands, accelwork *ws, accelobs *obs);
void free_accelobs(accelobs *obs);
