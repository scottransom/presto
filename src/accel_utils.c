#include "accel.h"
#include "accelsearch_cmd.h"

#if defined (__GNUC__)
#define inline __inline__
#else
#undef inline
#endif

/*#undef USEMMAP*/

#ifdef USEMMAP
#include <unistd.h>
#include <sys/mman.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#endif

// Use OpenMP
#ifdef _OPENMP
#include <omp.h>
static int openmp_numthreads = 1;
void set_openmp_numthreads(int numthreads)
{
    int maxcpus = omp_get_num_procs();
    openmp_numthreads = (numthreads <= maxcpus) ? numthreads : maxcpus;
    // Make sure we are not dynamically setting the number of threads
    omp_set_dynamic(0);
    omp_set_num_threads(openmp_numthreads);
    printf("Starting the search using %d threads with OpenMP.\n\n",
           openmp_numthreads);
}
#endif

#define NEAREST_INT(x) (int) (x<0 ? x-0.5 : x+0.5)

/* Return 2**n */
#define index_to_twon(n) (1<<n)

/* Return x such that 2**x = n */
static inline int twon_to_index(int n)
{
    int x = 0;

    while (n > 1) {
        n >>= 1;
        x++;
    }
    return x;
}


static inline double calc_required_r(double harm_fract, double rfull)
/* Calculate the 'r' you need for subharmonic  */
/* harm_fract = harmnum / numharm if the       */
/* 'r' at the fundamental harmonic is 'rfull'. */
{
    return rint(ACCEL_RDR * rfull * harm_fract) * ACCEL_DR;
}


static inline int calc_required_z(double harm_fract, double zfull)
/* Calculate the 'z' you need for subharmonic  */
/* harm_fract = harmnum / numharm if the       */
/* 'z' at the fundamental harmonic is 'zfull'. */
{
    return NEAREST_INT(ACCEL_RDZ * zfull * harm_fract) * ACCEL_DZ;
}


static inline int calc_required_w(double harm_fract, double wfull)
/* Calculate the maximum 'w' needed for the given subharmonic  */
/* harm_fract = harmnum / numharm if the       */
/* 'w' at the fundamental harmonic is 'wfull'. */
{
    return NEAREST_INT(ACCEL_RDW * wfull * harm_fract) * ACCEL_DW;
}


static inline int index_from_r(double r, double lor)
/* Return an index for a Fourier Freq given an array that */
/* has stepsize ACCEL_DR and low freq 'lor'.              */
{
    return (int) ((r - lor) * ACCEL_RDR + DBLCORRECT);
}


static inline int index_from_z(double z, double loz)
/* Return an index for a Fourier Fdot given an array that */
/* has stepsize ACCEL_DZ and low freq dot 'loz'.              */
{
    return (int) ((z - loz) * ACCEL_RDZ + DBLCORRECT);
}


static inline int index_from_w(double w, double low)
/* Return an index for a Fourier Fdotdot given an array that */
/* has stepsize ACCEL_DW and low freq dotdot 'low'.              */
{
    return (int) ((w - low) * ACCEL_RDW + DBLCORRECT);
}


static void compare_rzw_cands(fourierprops *list, int nlist, char *notes)
{
    int ii, jj, kk;
    char tmp[30];

    for (ii = 0; ii < nlist; ii++) {
        for (jj = 0; jj < nlist; jj++) {
            if (ii == jj)
                continue;
            if (fabs(list[ii].r - list[jj].r) < 15.0 &&
                fabs(list[ii].z - list[jj].z) > 1.0 && list[ii].pow > list[jj].pow) {
                if (strncmp(notes + jj * 20, "                      ", 20) == 0) {
                    sprintf(tmp, "SL? of Cand %d", ii + 1);
                    memcpy(notes + jj * 20, tmp, 20);
                }
                continue;
            }
            for (kk = 1; kk < 61; kk++) {
                if ((fabs(list[ii].r - list[jj].r / kk) < list[jj].rerr * 3) &&
                    (fabs(list[ii].z - list[jj].z / kk) < list[jj].zerr * 2)) {
                    if (strncmp(notes + jj * 20, "                      ", 20) == 0) {
                        sprintf(tmp, "H %d of Cand %d", kk, ii + 1);
                        memcpy(notes + jj * 20, tmp, 20);
                        break;
                    }
                }
            }
        }
    }
}


static int calc_fftlen(int numharm, int harmnum, int max_zfull, int max_wfull,
                       accelobs *obs)
/* The fft length needed to properly process a subharmonic */
{
    int bins_needed, end_effects;
    double harm_fract;

    harm_fract = (double) harmnum / (double) numharm;
    bins_needed = (int) ceil(obs->corr_uselen * harm_fract) + 2;
    end_effects = 2 * ACCEL_NUMBETWEEN *
        w_resp_halfwidth(calc_required_z(harm_fract, max_zfull),
                         calc_required_w(harm_fract, max_wfull), LOWACC);
    return next_good_fftlen(bins_needed + end_effects);
}


static void init_kernel(int z, int w, int fftlen, kernel *kern)
{
    int numkern;
    fcomplex *tempkern;

    kern->z = z;
    kern->w = w;
    kern->fftlen = fftlen;
    kern->numbetween = ACCEL_NUMBETWEEN;
    kern->kern_half_width = w_resp_halfwidth((double) z, (double) w, LOWACC);
    numkern = 2 * kern->numbetween * kern->kern_half_width;
    kern->numgoodbins = kern->fftlen - numkern;
    kern->data = gen_cvect(kern->fftlen);
    tempkern = gen_w_response(0.0, kern->numbetween, kern->z, kern->w, numkern);
    place_complex_kernel(tempkern, numkern, kern->data, kern->fftlen);
    vect_free(tempkern);
    COMPLEXFFT(kern->data, kern->fftlen, -1);
}


static void free_kernel(kernel *kern)
{
    vect_free(kern->data);
}


kernel **gen_kernmatrix(int numz, int numw)
{
    int ii;
    kernel **kerns;

    kerns = (kernel **) malloc((size_t) numw * sizeof(kernel *));
    if (!kerns) {
        perror("\nError in 1st malloc() in gen_kernmatrix()");
        printf("\n");
        exit(-1);
    }
    kerns[0] = (kernel *) malloc((size_t) ((numz * numw) * sizeof(kernel)));
    if (!kerns[0]) {
        perror("\nError in 2nd malloc() in gen_kernmatrix()");
        printf("\n");
        exit(-1);
    }
    for (ii = 1; ii < numw; ii++)
        kerns[ii] = kerns[ii - 1] + numz;
    return kerns;
}


static void init_subharminfo(int numharm, int harmnum, int zmax, int wmax,
                             subharminfo *shi, accelobs *obs)
/* Note:  'zmax' is the overall maximum 'z' in the search while
          'wmax' is the overall maximum 'w' in the search       */
{
    int ii, jj, fftlen;
    double harm_fract;

    harm_fract = (double) harmnum / (double) numharm;
    shi->numharm = numharm;
    shi->harmnum = harmnum;
    shi->zmax = calc_required_z(harm_fract, zmax);
    shi->wmax = calc_required_w(harm_fract, wmax);
    if (numharm == 1 && harmnum == 1)
        fftlen = obs->fftlen;
    else
        fftlen = calc_fftlen(numharm, harmnum, zmax, wmax, obs);
    shi->numkern_zdim = (shi->zmax / ACCEL_DZ) * 2 + 1;
    shi->numkern_wdim = (shi->wmax / ACCEL_DW) * 2 + 1;
    shi->numkern = shi->numkern_zdim * shi->numkern_wdim;
    /* Allocate 2D array of kernels, with dimensions being z and w */
    shi->kern = gen_kernmatrix(shi->numkern_zdim, shi->numkern_wdim);
    /* Actually append kernels to each array element */
    for (ii = 0; ii < shi->numkern_wdim; ii++) {
        for (jj = 0; jj < shi->numkern_zdim; jj++) {
            init_kernel(-shi->zmax + jj * ACCEL_DZ,
                        -shi->wmax + ii * ACCEL_DW, fftlen, &shi->kern[ii][jj]);
        }
    }
}


subharminfo **create_subharminfos(accelobs *obs)
{
    double kern_ram_use = 0;
    int ii, jj, harmtosum, fftlen;
    subharminfo **shis;

    shis = (subharminfo **) malloc(obs->numharmstages * sizeof(subharminfo *));
    /* Prep the fundamental (actually, the highest harmonic) */
    shis[0] = (subharminfo *) malloc(2 * sizeof(subharminfo));
    init_subharminfo(1, 1, (int) obs->zhi, (int) obs->whi, &shis[0][0], obs);
    fftlen = obs->fftlen;
    kern_ram_use += shis[0][0].numkern * fftlen * sizeof(fcomplex);     // in Bytes
    if (obs->numw)
        printf
            ("  Harm  1/1 : %5d kernels, %4d < z < %-4d and %5d < w < %-5d (%5d pt FFTs)\n",
             shis[0][0].numkern, -shis[0][0].zmax, shis[0][0].zmax, -shis[0][0].wmax,
             shis[0][0].wmax, fftlen);
    else
        printf("  Harm  1/1 : %5d kernels, %4d < z < %-4d (%d pt FFTs)\n",
               shis[0][0].numkern, -shis[0][0].zmax, shis[0][0].zmax, fftlen);
    /* Prep the sub-harmonics if needed */
    if (!obs->inmem) {
        for (ii = 1; ii < obs->numharmstages; ii++) {
            harmtosum = index_to_twon(ii);
            shis[ii] = (subharminfo *) malloc(harmtosum * sizeof(subharminfo));
            for (jj = 1; jj < harmtosum; jj += 2) {
                init_subharminfo(harmtosum, jj, (int) obs->zhi,
                                 (int) obs->whi, &shis[ii][jj - 1], obs);
                fftlen =
                    calc_fftlen(harmtosum, jj, (int) obs->zhi, (int) obs->whi, obs);
                kern_ram_use += shis[ii][jj - 1].numkern * fftlen * sizeof(fcomplex);   // in Bytes
                if (obs->numw)
                    printf
                        ("  Harm %2d/%-2d: %5d kernels, %4d < z < %-4d and %5d < w < %-5d (%5d pt FFTs)\n",
                         jj, harmtosum, shis[ii][jj - 1].numkern,
                         -shis[ii][jj - 1].zmax, shis[ii][jj - 1].zmax,
                         -shis[ii][jj - 1].wmax, shis[ii][jj - 1].wmax, fftlen);
                else
                    printf
                        ("  Harm %2d/%-2d: %5d kernels, %4d < z < %-4d (%d pt FFTs)\n",
                         jj, harmtosum, shis[ii][jj - 1].numkern,
                         -shis[ii][jj - 1].zmax, shis[ii][jj - 1].zmax, fftlen);
            }
        }
    }
    printf("Total RAM used by correlation kernels:  %.3f GB\n",
           kern_ram_use / (1 << 30));
    return shis;
}


static void free_subharminfo(subharminfo *shi)
{
    int ii, jj;

    for (ii = 0; ii < shi->numkern_wdim; ii++) {
        for (jj = 0; jj < shi->numkern_zdim; jj++) {
            free_kernel(&shi->kern[ii][jj]);
        }
    }
    free(shi->kern);
}


void free_subharminfos(accelobs *obs, subharminfo **shis)
{
    int ii, jj, harmtosum;

    /* Free the sub-harmonics */
    if (!obs->inmem) {
        for (ii = 1; ii < obs->numharmstages; ii++) {
            harmtosum = index_to_twon(ii);
            for (jj = 1; jj < harmtosum; jj += 2) {
                free_subharminfo(&shis[ii][jj - 1]);
            }
            free(shis[ii]);
        }
    }
    /* Free the fundamental */
    free_subharminfo(&shis[0][0]);
    free(shis[0]);
    /* Free the container */
    free(shis);
}


static accelcand *create_accelcand(float power, float sigma,
                                   int numharm, double r, double z, double w)
{
    accelcand *obj;

    obj = (accelcand *) malloc(sizeof(accelcand));
    obj->power = power;
    obj->sigma = sigma;
    obj->numharm = numharm;
    obj->r = r;
    obj->z = z;
    obj->w = w;
    obj->pows = NULL;
    obj->hirs = NULL;
    obj->hizs = NULL;
    obj->hiws = NULL;
    obj->derivs = NULL;
    return obj;
}

void free_accelcand(gpointer data, gpointer user_data)
{
    user_data = NULL;
    if (((accelcand *) data)->pows) {
        vect_free(((accelcand *) data)->pows);
        vect_free(((accelcand *) data)->hirs);
        vect_free(((accelcand *) data)->hizs);
        vect_free(((accelcand *) data)->hiws);
        free(((accelcand *) data)->derivs);
    }
    free((accelcand *) data);
}


static int compare_accelcand_sigma(gconstpointer ca, gconstpointer cb)
/* Sorts from high to low sigma (ties are sorted by increasing r) */
{
    int result;
    accelcand *a, *b;

    a = (accelcand *) ca;
    b = (accelcand *) cb;
    result = (a->sigma < b->sigma) - (a->sigma > b->sigma);
    if (result)
        return result;
    else
        return (a->power < b->power) - (a->power > b->power);
}


GSList *sort_accelcands(GSList *list)
/* Sort the candidate list by decreasing sigma */
{
    return g_slist_sort(list, compare_accelcand_sigma);
}


static GSList *insert_new_accelcand(GSList *list, float power, float sigma,
                                    int numharm, double rr, double zz, double ww,
                                    int *added)
/* Checks the current list to see if there is already */
/* a candidate within ACCEL_CLOSEST_R bins.  If not,  */
/* it adds it to the list in increasing freq order.   */
{
    GSList *tmp_list = list, *prev_list = NULL, *new_list;
    double prev_diff_r = ACCEL_CLOSEST_R + 1.0, next_diff_r;

    *added = 0;
    if (!list) {
        new_list = g_slist_alloc();
        new_list->data =
            (gpointer *) create_accelcand(power, sigma, numharm, rr, zz, ww);
        *added = 1;
        return new_list;
    }

    /* Find the correct position in the list for the candidate */

    while ((tmp_list->next) && (((accelcand *) (tmp_list->data))->r < rr)) {
        prev_list = tmp_list;
        tmp_list = tmp_list->next;
    }
    next_diff_r = fabs(rr - ((accelcand *) (tmp_list->data))->r);
    if (prev_list)
        prev_diff_r = fabs(rr - ((accelcand *) (prev_list->data))->r);

    /* Similar candidate(s) is(are) present */

    if (prev_diff_r < ACCEL_CLOSEST_R) {
        /* Overwrite the prev cand */
        if (((accelcand *) (prev_list->data))->sigma < sigma) {
            free_accelcand(prev_list->data, NULL);
            prev_list->data = (gpointer *) create_accelcand(power, sigma,
                                                            numharm, rr, zz, ww);
            *added = 1;
        }
        if (next_diff_r < ACCEL_CLOSEST_R) {
            if (((accelcand *) (tmp_list->data))->sigma < sigma) {
                free_accelcand(tmp_list->data, NULL);
                if (*added) {
                    /* Remove the next cand */
                    list = g_slist_remove_link(list, tmp_list);
                    g_slist_free_1(tmp_list);
                } else {
                    /* Overwrite the next cand */
                    tmp_list->data = (gpointer *) create_accelcand(power, sigma,
                                                                   numharm, rr, zz,
                                                                   ww);
                    *added = 1;
                }
            }
        }
    } else if (next_diff_r < ACCEL_CLOSEST_R) {
        /* Overwrite the next cand */
        if (((accelcand *) (tmp_list->data))->sigma < sigma) {
            free_accelcand(tmp_list->data, NULL);
            tmp_list->data = (gpointer *) create_accelcand(power, sigma,
                                                           numharm, rr, zz, ww);
            *added = 1;
        }
    } else {                    /* This is a new candidate */
        new_list = g_slist_alloc();
        new_list->data =
            (gpointer *) create_accelcand(power, sigma, numharm, rr, zz, ww);
        *added = 1;
        if (!tmp_list->next &&
            (((accelcand *) (tmp_list->data))->r < (rr - ACCEL_CLOSEST_R))) {
            tmp_list->next = new_list;
            return list;
        }
        if (prev_list) {
            prev_list->next = new_list;
            new_list->next = tmp_list;
        } else {
            new_list->next = list;
            return new_list;
        }
    }
    return list;
}


/* Whether Fourier frequencies r1 and r2 are harmonics of a common
 * fundamental: hi/lo ~ n/m with 1 <= m, n <= N, holding hi to tol bins on
 * the shared comb (|m*hi - n*lo| <= tol*m).  N = min(maxharm, floor(sqrt(lo))):
 * two UNRELATED frequencies pass by chance with probability ~0.19 N^2 tol / lo,
 * so at low Fourier frequency (few turns in the observation) a fixed N = 16
 * merges a large fraction of all pairs.  The same rule as coherentsearch's. */
static int accel_harmonically_related(double r1, double r2, int maxharm, double tol)
{
    double lo = r1 < r2 ? r1 : r2, hi = r1 < r2 ? r2 : r1;
    if (!(lo > 0.0))
        return 0;
    int N = (int) floor(sqrt(floor(lo)));
    while ((double) N * N > floor(lo))
        N--;
    if (N > maxharm)
        N = maxharm;
    if (N < 1)
        N = 1;
    for (int m = 1; m <= N; m++) {
        double n = nearbyint(m * hi / lo);
        if (n < 1 || n > N)
            continue;
        if (fabs(m * hi - n * lo) <= tol * m)
            return 1;
    }
    return 0;
}

GSList *eliminate_harmonics(GSList *cands, int *numcands)
/* Eliminate obvious but less-significant harmonically-related candidates.  */
/* The candidates are not yet optimized here: genuine harmonics of injected */
/* pulsars sit within ~0.2 bins (90%) and ~0.35 bins (99%) of the exact     */
/* n/m multiple of their family's strongest member, hence tooclose.         */
{
    GSList *currentptr, *otherptr, *toocloseptr;
    accelcand *current_cand, *other_cand;
    int maxharm = 16, numremoved = 0;
    double tooclose = 0.35;

    currentptr = cands;
    while (currentptr->next) {
        current_cand = (accelcand *) (currentptr->data);
        otherptr = currentptr->next;
        do {
            other_cand = (accelcand *) (otherptr->data);
            int remove = accel_harmonically_related(current_cand->r, other_cand->r,
                                                    maxharm, tooclose);
            /* Remove the "other" cand */
            if (remove) {
                numremoved++;
                toocloseptr = otherptr;
                otherptr = otherptr->next;
                free_accelcand(other_cand, NULL);
                cands = g_slist_remove_link(cands, toocloseptr);
                g_slist_free_1(toocloseptr);
                *numcands = *numcands - 1;
            } else {
                otherptr = otherptr->next;
            }
        } while (otherptr);
        if (currentptr->next)
            currentptr = currentptr->next;
    }
    if (numremoved) {
        printf("Removed %d likely harmonically related candidates.\n", numremoved);
    }
    return cands;
}


void optimize_accelcand(accelcand *cand, accelobs *obs)
{
    int ii;
    double r, z, w;

    cand->pows = gen_dvect(cand->numharm);
    cand->hirs = gen_dvect(cand->numharm);
    cand->hizs = gen_dvect(cand->numharm);
    cand->hiws = gen_dvect(cand->numharm);
    cand->derivs = (rderivs *) malloc(sizeof(rderivs) * cand->numharm);

    if (obs->use_harmonic_polishing && (obs->mmap_file || obs->dat_input)) {
        if (obs->numw) {
            max_rzw_arr_harmonics(obs->fft, obs->numbins,
                                  cand->numharm,
                                  cand->r - obs->lobin,
                                  cand->z, cand->w, &r, &z, &w,
                                  cand->derivs, cand->pows);

        } else {
            max_rz_arr_harmonics(obs->fft, obs->numbins,
                                 cand->numharm,
                                 cand->r - obs->lobin,
                                 cand->z, &r, &z, cand->derivs, cand->pows);
        }
        for (ii = 0; ii < cand->numharm; ii++) {
            cand->hirs[ii] = (r + obs->lobin) * (ii + 1);
            cand->hizs[ii] = z * (ii + 1);
            cand->hiws[ii] = obs->numw ? w * (ii + 1) : 0.0;
        }
    } else {
        for (ii = 0; ii < cand->numharm; ii++) {
            if (obs->mmap_file || obs->dat_input) {
                if (obs->numw)
                    cand->pows[ii] = max_rzw_arr(obs->fft,
                                                 obs->numbins,
                                                 cand->r * (ii + 1) - obs->lobin,
                                                 cand->z * (ii + 1),
                                                 cand->w * (ii + 1),
                                                 &(cand->hirs[ii]),
                                                 &(cand->hizs[ii]),
                                                 &(cand->hiws[ii]),
                                                 &(cand->derivs[ii]));
                else
                    cand->pows[ii] = max_rz_arr(obs->fft,
                                                obs->numbins,
                                                cand->r * (ii + 1) - obs->lobin,
                                                cand->z * (ii + 1),
                                                &(cand->hirs[ii]),
                                                &(cand->hizs[ii]),
                                                &(cand->derivs[ii]));
            } else {
                if (obs->numw)
                    cand->pows[ii] = max_rzw_file(obs->fftfile,
                                                  cand->r * (ii + 1) - obs->lobin,
                                                  cand->z * (ii + 1),
                                                  cand->w * (ii + 1),
                                                  &(cand->hirs[ii]),
                                                  &(cand->hizs[ii]),
                                                  &(cand->hiws[ii]),
                                                  &(cand->derivs[ii]));
                else
                    cand->pows[ii] = max_rz_file(obs->fftfile,
                                                 cand->r * (ii + 1) - obs->lobin,
                                                 cand->z * (ii + 1),
                                                 &(cand->hirs[ii]),
                                                 &(cand->hizs[ii]),
                                                 &(cand->derivs[ii]));
            }
            cand->hirs[ii] += obs->lobin;
        }
    }
    cand->sigma = candidate_sigma(cand->power, cand->numharm,
                                  obs->numindep[twon_to_index(cand->numharm)]);
}


static void center_string(char *outstring, char *instring, int width)
{
    int len;

    len = strlen(instring);
    if (width < len) {
        printf("\nwidth < len (%d) in center_string(outstring, '%s', width=%d)\n",
               len, instring, width);
    }
    memset(outstring, ' ', width);
    outstring[width] = '\0';
    if (len >= width) {
        memcpy(outstring, instring, width);
    } else {
        memcpy(outstring + (width - len) / 2, instring, len);
    }
}


static void write_val_with_err(FILE *outfile, double val, double err,
                               int numerr, int width)
{
    int retval;
    char tmpstr[80], ctrstr[80];

    if (numerr == 1)
        retval = nice_output_1(tmpstr, val, err, 0);
    else if (numerr == 2)
        retval = nice_output_2(tmpstr, val, err, 0);
    else
        printf("\numerr = %d is out-of-range (1-2) in write_val_with_err()\n",
               numerr);
    center_string(ctrstr, tmpstr, width);
    fprintf(outfile, "%s  ", ctrstr);
}


void output_fundamentals(fourierprops *props, GSList *list,
                         accelobs *obs, infodata *idata)
{
    double accel = 0.0, accelerr = 0.0, coherent_pow;
    int ii, jj, numcols = 13, numcands, *width, *error;
    int widths[13] = { 4, 5, 6, 8, 4, 16, 15, 15, 15, 11, 11, 15, 20 };
    int errors[13] = { 0, 0, 0, 0, 0, 1, 1, 2, 1, 2, 2, 2, 0 };
    char tmpstr[80], ctrstr[80], *notes;
    accelcand *cand;
    GSList *listptr;
    rzwerrs errs;
    static char **title;
    static char *titles1[] = { "", "", "Summed", "Coherent", "Num", "Period",
        "Frequency", "FFT 'r'", "Freq Deriv", "FFT 'z'", "FFT 'w'",
        "Accel", ""
    };
    static char *titles2[] = { "Cand", "Sigma", "Power", "Power", "Harm", "(ms)",
        "(Hz)", "(bin)", "(Hz/s)", "(bins)", "(bins)",
        "(m/s^2)", "Notes"
    };

    numcands = g_slist_length(list);
    listptr = list;

    /* Close the old work file and open the cand file */

    if (!obs->dat_input)
        fclose(obs->workfile);  /* Why is this here? -A */
    obs->workfile = chkfopen(obs->accelnm, "w");

    /* Set our candidate notes to all spaces */

    notes = (char *) malloc(numcands * widths[numcols - 1]);
    memset(notes, ' ', numcands * widths[numcols - 1]);

    /* Compare the candidates with the pulsar database */

    if (strncmp(idata->telescope, "None", 4) != 0) {
        if (dms2rad(idata->ra_h, idata->ra_m, idata->ra_s) != 0.0 &&
            hms2rad(idata->dec_d, idata->dec_m, idata->dec_s) != 0.0) {
            for (ii = 0; ii < numcands; ii++) {
                comp_psr_to_cand(props + ii, idata, notes + ii * 20, 0);
            }
        }
    }

    /* Compare the candidates with themselves */

    compare_rzw_cands(props, numcands, notes);

    /* Print the header */

    width = widths;
    title = titles1;
    for (ii = 0; ii < numcols - 1; ii++) {
        if (obs->numw == 0 && ii == 10) {       // Skip jerk parts
            title++;
            width++;
            continue;
        } else {
            center_string(ctrstr, *title++, *width++);
            fprintf(obs->workfile, "%s  ", ctrstr);
        }
    }
    center_string(ctrstr, *title++, *width++);
    fprintf(obs->workfile, "%s\n", ctrstr);

    width = widths;
    title = titles2;
    for (ii = 0; ii < numcols - 1; ii++) {
        if (obs->numw == 0 && ii == 10) {       // Skip jerk parts
            title++;
            width++;
            continue;
        } else {
            center_string(ctrstr, *title++, *width++);
            fprintf(obs->workfile, "%s  ", ctrstr);
        }
    }
    center_string(ctrstr, *title++, *width++);
    fprintf(obs->workfile, "%s\n", ctrstr);

    width = widths;
    for (ii = 0; ii < numcols - 1; ii++) {
        if (obs->numw == 0 && ii == 10) {       // Skip jerk parts
            width++;
            continue;
        } else {
            memset(tmpstr, '-', *width);
            tmpstr[*width++] = '\0';
            fprintf(obs->workfile, "%s--", tmpstr);
        }
    }
    memset(tmpstr, '-', *width++);
    tmpstr[widths[ii]] = '\0';
    fprintf(obs->workfile, "%s\n", tmpstr);

    /* Print the fundamentals */

    for (ii = 0; ii < numcands; ii++) {
        width = widths;
        error = errors;
        cand = (accelcand *) (listptr->data);
        calc_rzwerrs(props + ii, obs->T, &errs);

        {                       /* Calculate the coherently summed power */
            double coherent_r = 0.0, coherent_i = 0.0;
            double phs0, phscorr, amp;
            rderivs harm;

            /* These phase calculations assume the fundamental is best */
            /* Better to irfft them and check the amplitude */
            phs0 = cand->derivs[0].phs;
            for (jj = 0; jj < cand->numharm; jj++) {
                harm = cand->derivs[jj];
                if (obs->nph > 0.0)
                    amp = sqrt(harm.pow / obs->nph);
                else
                    amp = sqrt(harm.pow / harm.locpow);
                phscorr = phs0 - fmod((jj + 1.0) * phs0, TWOPI);
                coherent_r += amp * cos(harm.phs + phscorr);
                coherent_i += amp * sin(harm.phs + phscorr);
            }
            coherent_pow = coherent_r * coherent_r + coherent_i * coherent_i;
        }

        sprintf(tmpstr, "%-4d", ii + 1);
        center_string(ctrstr, tmpstr, *width++);
        error++;
        fprintf(obs->workfile, "%s  ", ctrstr);

        sprintf(tmpstr, "%.2f", cand->sigma);
        center_string(ctrstr, tmpstr, *width++);
        error++;
        fprintf(obs->workfile, "%s  ", ctrstr);

        sprintf(tmpstr, "%.2f", cand->power);
        center_string(ctrstr, tmpstr, *width++);
        error++;
        fprintf(obs->workfile, "%s  ", ctrstr);

        sprintf(tmpstr, "%.2f", coherent_pow);
        center_string(ctrstr, tmpstr, *width++);
        error++;
        fprintf(obs->workfile, "%s  ", ctrstr);

        sprintf(tmpstr, "%d", cand->numharm);
        center_string(ctrstr, tmpstr, *width++);
        error++;
        fprintf(obs->workfile, "%s  ", ctrstr);

        write_val_with_err(obs->workfile, errs.p * 1000.0, errs.perr * 1000.0,
                           *error++, *width++);
        write_val_with_err(obs->workfile, errs.f, errs.ferr, *error++, *width++);
        write_val_with_err(obs->workfile, props[ii].r, props[ii].rerr,
                           *error++, *width++);
        write_val_with_err(obs->workfile, errs.fd, errs.fderr, *error++, *width++);
        write_val_with_err(obs->workfile, props[ii].z, props[ii].zerr,
                           *error++, *width++);
        if (obs->numw) {
            write_val_with_err(obs->workfile, props[ii].w, props[ii].werr,
                               *error++, *width++);
        } else {
            error++;
            width++;
        }
        accel = props[ii].z * SOL / (obs->T * obs->T * errs.f);
        accelerr = props[ii].zerr * SOL / (obs->T * obs->T * errs.f);
        write_val_with_err(obs->workfile, accel, accelerr, *error++, *width++);
        fprintf(obs->workfile, "  %.20s\n", notes + ii * 20);
        fflush(obs->workfile);
        listptr = listptr->next;
    }
    fprintf(obs->workfile, "\n\n");
    free(notes);
}


void output_harmonics(GSList *list, accelobs *obs, infodata *idata)
{
    int ii, jj, numcols = 15, numcands;
    int widths[15] = { 5, 4, 5, 15, 11, 18, 13, 12, 9, 12, 9, 12, 10, 10, 20 };
    int errors[15] = { 0, 0, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 2, 2, 0 };
    char tmpstr[30], ctrstr[30], notes[21], *command;
    accelcand *cand;
    GSList *listptr;
    fourierprops props;
    rzwerrs errs;
    static char *titles1[] = { "", "", "", "Power /", "Raw",
        "FFT 'r'", "Pred 'r'", "FFT 'z'", "Pred 'z'", "FFT 'w'", "Pred 'w'",
        "Phase", "Centroid", "Purity", ""
    };
    static char *titles2[] = { "Cand", "Harm", "Sigma", "Loc Pow", "Power",
        "(bin)", "(bin)", "(bins)", "(bins)", "(bins)", "(bins)",
        "(rad)", "(0-1)", "<p> = 1", "Notes"
    };

    numcands = g_slist_length(list);
    listptr = list;

    /* Print the header */

    for (ii = 0; ii < numcols - 1; ii++) {
        if (obs->numw == 0 && (ii == 9 || ii == 10)) {  // Skip jerk parts
            continue;
        } else {
            center_string(ctrstr, titles1[ii], widths[ii]);
            fprintf(obs->workfile, "%s  ", ctrstr);
        }
    }
    center_string(ctrstr, titles1[ii], widths[ii]);
    fprintf(obs->workfile, "%s\n", ctrstr);
    for (ii = 0; ii < numcols - 1; ii++) {
        if (obs->numw == 0 && (ii == 9 || ii == 10)) {  // Skip jerk parts
            continue;
        } else {
            if (obs->nph > 0.0 && ii == 3)      /*  HAAACK!!! */
                center_string(ctrstr, "NumPhot", widths[ii]);
            else
                center_string(ctrstr, titles2[ii], widths[ii]);
            fprintf(obs->workfile, "%s  ", ctrstr);
        }
    }
    center_string(ctrstr, titles2[ii], widths[ii]);
    fprintf(obs->workfile, "%s\n", ctrstr);
    for (ii = 0; ii < numcols - 1; ii++) {
        if (obs->numw == 0 && (ii == 9 || ii == 10)) {  // Skip jerk parts
            continue;
        } else {
            memset(tmpstr, '-', widths[ii]);
            tmpstr[widths[ii]] = '\0';
            fprintf(obs->workfile, "%s--", tmpstr);
        }
    }
    memset(tmpstr, '-', widths[ii]);
    tmpstr[widths[ii]] = '\0';
    fprintf(obs->workfile, "%s\n", tmpstr);

    /* Print the harmonics */

    for (ii = 0; ii < numcands; ii++) {
        cand = (accelcand *) (listptr->data);
        for (jj = 0; jj < cand->numharm; jj++) {
            if (obs->nph > 0.0) {
                double tmp_locpow;

                tmp_locpow = cand->derivs[jj].locpow;
                cand->derivs[jj].locpow = obs->nph;
                calc_props(cand->derivs[jj], cand->hirs[jj],
                           cand->hizs[jj], cand->hiws[jj], &props);
                cand->derivs[jj].locpow = tmp_locpow;
            } else {
                calc_props(cand->derivs[jj], cand->hirs[jj],
                           cand->hizs[jj], cand->hiws[jj], &props);
            }
            if (obs->numw) {
                /* calc_props() gives the error of each parameter when the    */
                /* others are known.  But r and w are correlated (coefficient */
                /* -sqrt(0.7)), so fitting both increases their errors.       */
                props.rerr *= sqrt(10.0 / 3.0);
                props.werr *= sqrt(10.0 / 3.0);
            }
            calc_rzwerrs(&props, obs->T, &errs);
            if (strncmp(idata->telescope, "None", 4) != 0) {
                comp_psr_to_cand(&props, idata, notes, 0);
            } else {
                memset(notes, ' ', 20);
                notes[20] = '\0';
            }
            if (jj == 0)
                sprintf(tmpstr, " %-4d", ii + 1);
            else
                sprintf(tmpstr, "     ");
            center_string(ctrstr, tmpstr, widths[0]);
            fprintf(obs->workfile, "%s  ", ctrstr);
            sprintf(tmpstr, "%-4d", jj + 1);
            center_string(ctrstr, tmpstr, widths[1]);
            fprintf(obs->workfile, "%s  ", ctrstr);
            sprintf(tmpstr, "%.2f", candidate_sigma(props.pow, 1, 1));
            center_string(ctrstr, tmpstr, widths[2]);
            fprintf(obs->workfile, "%s  ", ctrstr);
            write_val_with_err(obs->workfile, props.pow, props.powerr,
                               errors[3], widths[3]);
            sprintf(tmpstr, "%.3g", props.rawpow);
            center_string(ctrstr, tmpstr, widths[4]);
            fprintf(obs->workfile, "%s  ", ctrstr);
            write_val_with_err(obs->workfile, props.r, props.rerr,
                               errors[5], widths[5]);
            sprintf(tmpstr, "%.2f", cand->r * (jj + 1));
            center_string(ctrstr, tmpstr, widths[6]);
            fprintf(obs->workfile, "%s  ", ctrstr);
            write_val_with_err(obs->workfile, props.z, props.zerr,
                               errors[7], widths[7]);
            sprintf(tmpstr, "%.2f", cand->z * (jj + 1));
            center_string(ctrstr, tmpstr, widths[8]);
            fprintf(obs->workfile, "%s  ", ctrstr);
            if (obs->numw) {
                write_val_with_err(obs->workfile, props.w, props.werr,
                                   errors[9], widths[9]);
                sprintf(tmpstr, "%.2f", cand->w * (jj + 1));
                center_string(ctrstr, tmpstr, widths[10]);
                fprintf(obs->workfile, "%s  ", ctrstr);
            }
            write_val_with_err(obs->workfile, props.phs, props.phserr,
                               errors[11], widths[11]);
            write_val_with_err(obs->workfile, props.cen, props.cenerr,
                               errors[12], widths[12]);
            write_val_with_err(obs->workfile, props.pur, props.purerr,
                               errors[13], widths[13]);
            fprintf(obs->workfile, "  %.20s\n", notes);
            fflush(obs->workfile);
        }
        listptr = listptr->next;
    }
    fprintf(obs->workfile, "\n\n");
    fclose(obs->workfile);
    command = malloc(strlen(obs->rootfilenm) + strlen(obs->accelnm) + 20);
    sprintf(command, "cat %s.inf >> %s", obs->rootfilenm, obs->accelnm);
    system(command);
    free(command);
}


void print_accelcand(gpointer data, gpointer user_data)
{
    accelcand *obj = (accelcand *) data;

    user_data = NULL;
    printf
        ("sigma: %-7.4f  pow: %-7.2f  harm: %-2d  r: %-14.4f  z: %-10.4f  w: %-10.2f\n",
         obj->sigma, obj->power, obj->numharm, obj->r, obj->z, obj->w);
}


static void fill_fourier_amplitudes(long long lobin, int numbins, accelobs *obs,
                                    fcomplex *out)
/* Put the numbins amplitudes starting at bin lobin in out, zero-padded */
/* past either end of the spectrum.                                     */
{
    if (obs->mmap_file || obs->dat_input) {
        long long ii, offset = 0, firstbin, newnumbins;
        fcomplex zeros = { 0.0, 0.0 };

        // zero-pad if we try to read before the beginning of the FFT
        if (lobin - obs->lobin < 0) {
            offset = llabs(lobin - obs->lobin);
            for (ii = 0; ii < offset; ii++)
                out[ii] = zeros;
        }
        firstbin = (lobin - obs->lobin) + offset;
        newnumbins = numbins - offset;

        // zero-pad if we try to read beyond the end of the FFT
        if (firstbin + newnumbins > obs->numbins) {
            long long numpad = firstbin + newnumbins - obs->numbins;
            newnumbins = newnumbins - numpad;
            for (ii = numbins - numpad; ii < numbins; ii++)
                out[ii] = zeros;
        }
        // Now grab the data we need
        memcpy(out + offset, obs->fft + firstbin, sizeof(fcomplex) * newnumbins);
    } else {
        fcomplex *tmp;
        // The file position is shared by all threads
#ifdef _OPENMP
#pragma omp critical(accel_fftfile)
#endif
        tmp = read_fcomplex_file(obs->fftfile, lobin - obs->lobin, numbins);
        memcpy(out, tmp, sizeof(fcomplex) * numbins);
        vect_free(tmp);
    }
}


fcomplex *get_fourier_amplitudes(long long lobin, int numbins, accelobs *obs)
{
    fcomplex *data = gen_cvect(numbins);
    fill_fourier_amplitudes(lobin, numbins, obs, data);
    return data;
}


/* The FFTW plans for the correlations, one pair per FFT length.  They */
/* are made once, before the search (FFTW planning is not thread-safe), */
/* and executed with the new-array functions by every thread.           */
#define ACCEL_MAXPLANS 64
static struct {
    int fftlen;
    fftwf_plan fwd;             /* in place, like fftwcall() */
    fftwf_plan inv;             /* out of place */
} accel_plans[ACCEL_MAXPLANS];
static int accel_numplans = 0;

static void add_accel_plans(int fftlen)
{
    for (int ii = 0; ii < accel_numplans; ii++)
        if (accel_plans[ii].fftlen == fftlen)
            return;
    if (accel_numplans == ACCEL_MAXPLANS) {
        printf("\nError: too many FFT lengths (%d) in add_accel_plans()\n\n",
               ACCEL_MAXPLANS);
        exit(1);
    }
    fcomplex *tmpdat = gen_cvect(fftlen);
    fcomplex *tmpout = gen_cvect(fftlen);
    // The same plans as before plan caching, so the results are the same:
    // the forward one as fftwcall() (COMPLEXFFT) makes it, and the inverse
    // one as subharm_fderivs_vol() used to make it on every call.
    unsigned int fwdflag = (fftlen > 16384) ? FFTW_ESTIMATE : FFTW_MEASURE;
    accel_plans[accel_numplans].fftlen = fftlen;
    accel_plans[accel_numplans].fwd =
        fftwf_plan_dft_1d(fftlen, (fftwf_complex *) tmpdat,
                          (fftwf_complex *) tmpdat, -1, fwdflag);
    accel_plans[accel_numplans].inv =
        fftwf_plan_dft_1d(fftlen, (fftwf_complex *) tmpdat,
                          (fftwf_complex *) tmpout, +1,
                          FFTW_MEASURE | FFTW_DESTROY_INPUT);
    accel_numplans++;
    vect_free(tmpdat);
    vect_free(tmpout);
}

static int accel_plan_index(int fftlen)
{
    for (int ii = 0; ii < accel_numplans; ii++)
        if (accel_plans[ii].fftlen == fftlen)
            return ii;
    printf("\nError: no FFTW plan for length %d in accel_plan_index()\n\n", fftlen);
    exit(1);
}

void accel_make_plans(subharminfo **shis, accelobs *obs)
/* Make the FFTW plans for every FFT length the search uses */
{
    read_wisdom();
    add_accel_plans(shis[0][0].kern[0][0].fftlen);
    /* In-memory searches have no subharmonic kernels */
    for (int ii = 1; !obs->inmem && ii < obs->numharmstages; ii++) {
        int harmtosum = 1 << ii;
        for (int jj = 1; jj < harmtosum; jj += 2)
            add_accel_plans(shis[ii][jj - 1].kern[0][0].fftlen);
    }
}

void accel_free_plans(void)
{
    for (int ii = 0; ii < accel_numplans; ii++) {
        fftwf_destroy_plan(accel_plans[ii].fwd);
        fftwf_destroy_plan(accel_plans[ii].inv);
    }
    accel_numplans = 0;
}


/* An ffdotpows with buffers that are reused from call to call.  Slot 0  */
/* is the fundamental, and slot 1 + harmnum / 2 holds odd subharmonic    */
/* harmnum of the current stage: add_search_ffdotpows() needs all of a   */
/* stage's subharmonics at once.                                         */
typedef struct accelslot {
    ffdotpows ffdot;
    float *buf;                 /* the powers, rows contiguous */
    size_t bufsize;
    float **rows;
    size_t numrows;
    float ***planes;
    int numplanes;
    int *rinds;                 /* corr_uselen r indices */
    unsigned short *zinds;      /* numz z indices */
} accelslot;

struct accelwork {
    int numslots;
    accelslot *slots;
    int maxfftlen;
    fcomplex *data;             /* the raw amplitudes */
    float *normpows;            /* their powers, for the normalization */
    fcomplex *pdata;            /* spread and FFTd amplitudes */
    fcomplex *tmpdat, *tmpout;  /* correlation buffers */
    accelhit *hits;             /* hits found by search_ffdotpows() */
    int numhits, maxhits;
};

static inline int harm_slot(int numharm, int harmnum)
{
    return (numharm == 1) ? 0 : 1 + harmnum / 2;
}

accelwork *create_accelwork(subharminfo **shis, accelobs *obs)
{
    accelwork *ws = (accelwork *) calloc(1, sizeof(accelwork));

    ws->numslots = 1 + ((obs->numharmstages > 1) ? (1 << (obs->numharmstages - 1)) / 2 : 0);
    ws->slots = (accelslot *) calloc(ws->numslots, sizeof(accelslot));
    ws->maxfftlen = shis[0][0].kern[0][0].fftlen;
    /* In-memory searches have no subharmonic kernels */
    for (int ii = 1; !obs->inmem && ii < obs->numharmstages; ii++) {
        int harmtosum = 1 << ii;
        for (int jj = 1; jj < harmtosum; jj += 2)
            if (shis[ii][jj - 1].kern[0][0].fftlen > ws->maxfftlen)
                ws->maxfftlen = shis[ii][jj - 1].kern[0][0].fftlen;
    }
    for (int ii = 1; ii < ws->numslots; ii++) {
        ws->slots[ii].rinds = (int *) malloc(obs->corr_uselen * sizeof(int));
        ws->slots[ii].zinds =
            (unsigned short *) malloc(obs->numz * sizeof(unsigned short));
    }
    ws->data = gen_cvect(ws->maxfftlen / ACCEL_NUMBETWEEN);
    ws->normpows = gen_fvect(ws->maxfftlen / ACCEL_NUMBETWEEN);
    ws->pdata = gen_cvect(ws->maxfftlen);
    ws->tmpdat = gen_cvect(ws->maxfftlen);
    ws->tmpout = gen_cvect(ws->maxfftlen);
    ws->maxhits = 64;
    ws->hits = (accelhit *) malloc(ws->maxhits * sizeof(accelhit));
    return ws;
}

void free_accelwork(accelwork *ws)
{
    for (int ii = 0; ii < ws->numslots; ii++) {
        accelslot *sl = ws->slots + ii;
        if (sl->buf)
            vect_free(sl->buf);
        free(sl->rows);
        free(sl->planes);
        free(sl->rinds);
        free(sl->zinds);
    }
    free(ws->slots);
    vect_free(ws->data);
    vect_free(ws->normpows);
    vect_free(ws->pdata);
    vect_free(ws->tmpdat);
    vect_free(ws->tmpout);
    free(ws->hits);
    free(ws);
}

static void slot_powers(accelslot *sl, int numws, int numzs, int numrs)
/* Point sl->ffdot.powers at a numws x numzs x numrs array laid out as */
/* gen_f3Darr() does, growing the buffers if needed.                   */
{
    size_t numrows = (size_t) numws * numzs;
    /* add_gathered_row() may read a little past a subharmonic's last row */
    size_t size = numrows * numrs + ACCEL_ROWPAD;

    if (size > sl->bufsize) {
        if (sl->buf)
            vect_free(sl->buf);
        sl->buf = gen_fvect(size);
        sl->bufsize = size;
    }
    if (numrows > sl->numrows) {
        sl->rows = (float **) realloc(sl->rows, numrows * sizeof(float *));
        sl->numrows = numrows;
    }
    if (numws > sl->numplanes) {
        sl->planes = (float ***) realloc(sl->planes, numws * sizeof(float **));
        sl->numplanes = numws;
    }
    for (size_t ii = 0; ii < numrows; ii++)
        sl->rows[ii] = sl->buf + ii * numrs;
    for (int ii = 0; ii < numws; ii++)
        sl->planes[ii] = sl->rows + (size_t) ii * numzs;
    sl->ffdot.powers = sl->planes;
}

static ffdotpows *ffdot_geometry(int numharm, int harmnum, double fullrlo,
                                 double fullrhi, subharminfo *shi,
                                 accelobs *obs, accelwork *ws)
/* Set up the slot's ffdotpows for a block from fullrlo to fullrhi: its */
/* ranges, sizes, power array and (for subharmonics) lookup indices.    */
{
    accelslot *sl = ws->slots + harm_slot(numharm, harmnum);
    ffdotpows *ffdot = &sl->ffdot;

    /* Calculate and get the required amplitudes */
    double harm_fract = (double) harmnum / (double) numharm;
    double drlo = calc_required_r(harm_fract, fullrlo);
    double drhi = calc_required_r(harm_fract, fullrhi);
    ffdot->rlo = (long long) floor(drlo);
    ffdot->zlo = calc_required_z(harm_fract, obs->zlo);
    ffdot->wlo = calc_required_w(harm_fract, obs->wlo);

    /* Initialize the lookup indices */
    if (numharm > 1 && !obs->inmem) {
        for (int ii = 0; ii < obs->corr_uselen; ii++) {
            double rr = fullrlo + ii * ACCEL_DR;
            double subr = calc_required_r(harm_fract, rr);
            sl->rinds[ii] = index_from_r(subr, ffdot->rlo);
        }
        for (int ii = 0; ii < obs->numz; ii++) {
            double zz = obs->zlo + ii * ACCEL_DZ;
            double subz = calc_required_z(harm_fract, zz);
            sl->zinds[ii] = index_from_z(subz, ffdot->zlo);
        }
    }
    ffdot->rinds = sl->rinds;
    ffdot->zinds = sl->zinds;
    // The +1 below is important!
    ffdot->numrs = (int) ((ceil(drhi) - floor(drlo))
                          * ACCEL_RDR + DBLCORRECT) + 1;
    if (numharm == 1 && harmnum == 1) {
        ffdot->numrs = obs->corr_uselen;
    } else {
        if (ffdot->numrs % ACCEL_RDR)
            ffdot->numrs = (ffdot->numrs / ACCEL_RDR + 1) * ACCEL_RDR;
    }
    ffdot->numzs = shi->numkern_zdim;
    ffdot->numws = shi->numkern_wdim;
    slot_powers(sl, ffdot->numws, ffdot->numzs, ffdot->numrs);
    return ffdot;
}

int block_normalized(const accelobs *obs)
/* Whether the normalization of an amplitude depends on the block it is in: */
/* see get_normalized_amplitudes()                                          */
{
    return !(obs->nph > 0.0 || obs->norm_type == 2);
}


void get_normalized_amplitudes(long long lobin, int numdata, accelobs *obs,
                               float *powers, fcomplex *data)
/* Fill data with the numdata Fourier amplitudes from bin lobin on,      */
/* normalized as the user asked.  powers is scratch space for numdata    */
/* floats (only the block normalizations use it).                         */
{
    float powargr, powargi;

    fill_fourier_amplitudes(lobin, numdata, obs, data);

    // Normalize the Fourier amplitudes
    if (obs->nph > 0.0) {
        //  Use freq 0 normalization if requested (i.e. photons)
        double norm = 1.0 / sqrt(obs->nph);
        for (int ii = 0; ii < numdata; ii++) {
            data[ii].r *= norm;
            data[ii].i *= norm;
        }
    } else if (obs->norm_type == 2) {
        // -nonorm: the powers are already normalized (e.g. by rednoise)
    } else if (obs->norm_type == 0) {
        // default block median normalization
        for (int ii = 0; ii < numdata; ii++) {
            powers[ii] = POWER(data[ii].r, data[ii].i);
        }
        double norm = 1.0 / sqrt(median(powers, numdata) / log(2.0));
        for (int ii = 0; ii < numdata; ii++) {
            data[ii].r *= norm;
            data[ii].i *= norm;
        }
    } else {
        // optional running double-tophat local-power normalization
        float *loc_powers;
        for (int ii = 0; ii < numdata; ii++) {
            powers[ii] = POWER(data[ii].r, data[ii].i);
        }
        // corr_loc_pow() keeps its kernel in static variables
#ifdef _OPENMP
#pragma omp critical(accel_corr_loc_pow)
#endif
        loc_powers = corr_loc_pow(powers, numdata);
        for (int ii = 0; ii < numdata; ii++) {
            float norm = invsqrtf(loc_powers[ii]);
            data[ii].r *= norm;
            data[ii].i *= norm;
        }
        vect_free(loc_powers);
    }
}


static ffdotpows *subharm_fderivs_rows(int numharm, int harmnum,
                                       double fullrlo, double fullrhi,
                                       subharminfo *shi, accelobs *obs,
                                       accelwork *ws, const unsigned char *need)
/* subharm_fderivs_vol(), but if need is not NULL, compute only the (w, z) */
/* rows ii, jj where need[ii * numkern_zdim + jj] is set.                  */
{
    ffdotpows *ffdot = ffdot_geometry(numharm, harmnum, fullrlo, fullrhi,
                                      shi, obs, ws);
    const int plan = accel_plan_index(shi->kern[0][0].fftlen);

    /* Determine the largest kernel halfwidth needed to analyze the current subharmonic */
    /* Verified numerically that, as long as we have symmetric z's and w's, */
    /* shi->kern[0][0].kern_half_width is the maximal halfwidth over the range of w's and z's */
    int binoffset = shi->kern[0][0].kern_half_width;
    int fftlen = shi->kern[0][0].fftlen;
    fcomplex *data = ws->data;
    get_normalized_amplitudes(ffdot->rlo - binoffset, fftlen / ACCEL_NUMBETWEEN,
                              obs, ws->normpows, data);

    // Prep, spread, and FFT the data
    fcomplex *pdata = ws->pdata;
    spread_no_pad(data, fftlen / ACCEL_NUMBETWEEN, pdata, fftlen, ACCEL_NUMBETWEEN);
    fftwf_execute_dft(accel_plans[plan].fwd, (fftwf_complex *) pdata,
                      (fftwf_complex *) pdata);

    // Perform the correlations
    {
        const float norm = 1.0 / (fftlen * fftlen);
        const int offset = binoffset * ACCEL_NUMBETWEEN;
        // tmpdat gets overwritten during the correlation
        fcomplex *tmpdat = ws->tmpdat;
        fcomplex *tmpout = ws->tmpout;

        for (int ii = 0; ii < ffdot->numws; ii++) {
            for (int jj = 0; jj < ffdot->numzs; jj++) {
                if (need && !need[ii * ffdot->numzs + jj])
                    continue;
                float *fkern = (float *) shi->kern[ii][jj].data;
                float *fpdata = (float *) pdata;
                float *fdata = (float *) tmpdat;
                float *outpows = ffdot->powers[ii][jj];
                // multiply data and kernel
                // (using floats for better vectorization).  Write plain
                // multiply-adds rather than fmaf(): the compiler fuses them
                // into FMA instructions wherever the target has them, but on
                // a CPU target without FMA (e.g. conda-forge's x86-64
                // baseline) each fmaf() is an exact-rounding libm call that
                // also blocks vectorization -- ~70% of accelsearch's runtime.
#if (defined(__GNUC__) || defined(__GNUG__)) &&         \
    !(defined(__clang__) || defined(__INTEL_COMPILER))
#pragma GCC ivdep
#endif
                for (int kk = 0; kk < fftlen * 2; kk += 2) {
                    const float dr = fpdata[kk], di = fpdata[kk + 1];
                    const float kr = fkern[kk], ki = fkern[kk + 1];
                    fdata[kk] = dr * kr + di * ki;
                    fdata[kk + 1] = di * kr - dr * ki;
                }
                // Do the inverse FFT (tmpdat -> tmpout)
                fftwf_execute_dft(accel_plans[plan].inv, (fftwf_complex *) tmpdat,
                                  (fftwf_complex *) tmpout);
                // Turn the good parts of the result into powers and store
                // them in the output matrix
                fdata = (float *) tmpout;
#if (defined(__GNUC__) || defined(__GNUG__)) &&         \
    !(defined(__clang__) || defined(__INTEL_COMPILER))
#pragma GCC ivdep
#endif
                for (int kk = 0; kk < ffdot->numrs; kk++) {
                    const int ind = 2 * (kk + offset);
                    outpows[kk] = (fdata[ind] * fdata[ind] +
                                   fdata[ind + 1] * fdata[ind + 1]) * norm;
                }
            }
        }
    }
    return ffdot;
}


ffdotpows *subharm_fderivs_vol(int numharm, int harmnum,
                               double fullrlo, double fullrhi,
                               subharminfo *shi, accelobs *obs, accelwork *ws)
/* Compute the f-fdot plane (or f-fdot-fdotdot volume) of subharmonic   */
/* harmnum/numharm for the block from fullrlo to fullrhi.  The result   */
/* lives in ws and is overwritten by the next call (the fundamental by  */
/* the next fundamental, a subharmonic by the next subharmonic).        */
/* Single-threaded: the search runs blocks in parallel.                 */
{
    return subharm_fderivs_rows(numharm, harmnum, fullrlo, fullrhi,
                                shi, obs, ws, NULL);
}

ffdotpows *ffdotplane_to_fund(double fullrlo, double fullrhi, subharminfo *shi,
                              accelobs *obs, accelwork *ws, int trans)
/* For in-memory searches: the fundamental for the block from fullrlo  */
/* to fullrhi, copied back out of the full f-fdot plane (as stored by  */
/* fund_to_ffdotplane(), or fund_to_ffdotplane_trans() if trans).      */
{
    ffdotpows *ffd = ffdot_geometry(1, 1, fullrlo, fullrhi, shi, obs, ws);

    if (trans) {
        const float *inpow = obs->ffdotplane + ffd->rlo * ACCEL_RDR * ffd->numzs;
        for (int ii = 0; ii < ffd->numrs; ii++) {
            float *outpow = ffd->powers[0][0] + ii;
            for (int jj = 0; jj < ffd->numzs; jj++, outpow += ffd->numrs)
                *outpow = *inpow++;
        }
    } else {
        const long long rlen = (obs->highestbin + obs->corr_uselen) * ACCEL_RDR;
        for (int ii = 0; ii < ffd->numzs; ii++) {
            const float *inpow = obs->ffdotplane + ii * rlen + ffd->rlo * ACCEL_RDR;
            memcpy(ffd->powers[0][ii], inpow, ffd->numrs * sizeof(float));
        }
    }
    return ffd;
}

ffdotpows *copy_ffdotpows(ffdotpows *orig)
{
    int ii;
    ffdotpows *copy;

    copy = (ffdotpows *) malloc(sizeof(ffdotpows));
    copy->numrs = orig->numrs;
    copy->numzs = orig->numzs;
    copy->numws = orig->numws;
    copy->rlo = orig->rlo;
    copy->zlo = orig->zlo;
    copy->wlo = orig->wlo;
    copy->powers = gen_f3Darr(orig->numws, orig->numzs, orig->numrs);
    for (ii = 0; ii < (orig->numws * orig->numzs * orig->numrs); ii++)
        copy->powers[0][0][ii] = orig->powers[0][0][ii];
    return copy;
}


void fund_to_ffdotplane(ffdotpows *ffd, accelobs *obs)
{
    // This moves the fundamental's ffdot plane powers
    // into the one for the full array
    int ii;
    long long rlen = (obs->highestbin + obs->corr_uselen) * ACCEL_RDR;
    long long offset;
    float *outpow;

    for (ii = 0; ii < ffd->numzs; ii++) {
        offset = ii * rlen;
        outpow = obs->ffdotplane + offset + ffd->rlo * ACCEL_RDR;
        memcpy(outpow, ffd->powers[0][ii], ffd->numrs * sizeof(float));
    }
}


void fund_to_ffdotplane_trans(ffdotpows *ffd, accelobs *obs)
{
    // This moves the fundamental's ffdot plane powers
    // into the one for the full array, but with a transpose
    // so that points in both r and z directions are more
    // memory local (since numz << numr)
    int ii, jj;
    float *outpow = obs->ffdotplane + ffd->rlo * ACCEL_RDR * ffd->numzs;
    for (ii = 0; ii < ffd->numrs; ii++) {
        float *inpow = ffd->powers[0][0] + ii;
        for (jj = 0; jj < ffd->numzs; jj++, inpow += ffd->numrs) {
            *outpow++ = *inpow;
        }
    }
}


void free_ffdotpows(ffdotpows *ffd)
{
    vect_free(ffd->powers[0][0]);
    vect_free(ffd->powers[0]);
    vect_free(ffd->powers);
    free(ffd);
}

void inmem_add_ffdotpows(ffdotpows *fundamental, accelobs *obs,
                         int numharm, int harmnum)
{
    const int rlo = fundamental->rlo;
    const int numrs = fundamental->numrs;
    const int numzs = fundamental->numzs;
    const double harm_fract = (double) harmnum / (double) numharm;
    int *rinds;

    // Pre-compute the frequency lookup table
    rinds = gen_ivect(numrs);
    {
        int ii, rrint;
        for (ii = 0, rrint = ACCEL_RDR * rlo; ii < numrs; ii++, rrint++)
            rinds[ii] = (int) (rrint * harm_fract + 0.5);
    }

    // Now add all the powers
    {
        const int zlo = fundamental->zlo;
        const long long rlen = (obs->highestbin + obs->corr_uselen) * ACCEL_RDR;
        float *powptr = fundamental->powers[0][0];
        float *fdp = obs->ffdotplane;
        int jj, zz, zind, subz;
        float *inpows, *outpows;
        long long offset;
        for (int ii = 0; ii < numzs; ii++) {
            zz = zlo + ii * ACCEL_DZ;
            subz = calc_required_z(harm_fract, zz);
            zind = index_from_z(subz, zlo);
            offset = zind * rlen;
            inpows = fdp + offset;
            outpows = powptr + ii * numrs;
#if (defined(__GNUC__) || defined(__GNUG__)) && \
    !(defined(__clang__) || defined(__INTEL_COMPILER))
#pragma GCC ivdep
#endif
            for (jj = 0; jj < numrs; jj++) {
                outpows[jj] += inpows[rinds[jj]];
            }
        }
    }
    vect_free(rinds);
}


void inmem_add_ffdotpows_trans(ffdotpows *fundamental, accelobs *obs,
                               int numharm, int harmnum)
{
    const int rlo = fundamental->rlo;
    const int numrs = fundamental->numrs;
    const int numzs = fundamental->numzs;
    const double harm_fract = (double) harmnum / (double) numharm;
    long *rinds;

    // Pre-compute the frequency lookup table
    rinds = gen_lvect(numrs);
    {
        int ii, rrint;
        for (ii = 0, rrint = ACCEL_RDR * rlo; ii < numrs; ii++, rrint++)
            rinds[ii] = (long) (rrint * harm_fract + 0.5) * numzs;
    }

    // Now add all the powers
    {
        const int zlo = fundamental->zlo;
        float *powptr = fundamental->powers[0][0];
        float *fdp = obs->ffdotplane;
        int ii, jj, zz, zind, subz;
        float *inpows, *outpows;
        for (ii = 0; ii < numzs; ii++) {
            zz = zlo + ii * ACCEL_DZ;
            subz = calc_required_z(harm_fract, zz);
            zind = index_from_z(subz, zlo);
            inpows = fdp + zind;
            outpows = powptr + ii * numrs;
#if (defined(__GNUC__) || defined(__GNUG__)) && \
    !(defined(__clang__) || defined(__INTEL_COMPILER))
#pragma GCC ivdep
#endif
            for (jj = 0; jj < numrs; jj++)
                outpows[jj] += inpows[rinds[jj]];
        }
    }
    vect_free(rinds);
}


static inline int count_row_hits(const float *restrict row, int numrs, float powcut)
/* The number of powers in a row that are not <= powcut (so NaNs count, as in */
/* the scalar test in record_row_hits()).  An integer reduction, so it        */
/* vectorizes without -ffast-math.                                            */
{
    int count = 0;
    for (int kk = 0; kk < numrs; kk++)
        count += !(row[kk] <= powcut);
    return count;
}


static void record_row_hits(const ffdotpows *ffdot, int ii, int jj, int numharm,
                            const accelobs *obs, accelwork *ws)
/* Append the powers in row (ii, jj) of ffdot that are above the stage's */
/* power cutoff to ws's hits, in r order.  Skip those above obs->rhi,   */
/* since the last block can extend past it.                             */
{
    const float powcut = obs->powcut[twon_to_index(numharm)];
    const long long numindep = obs->numindep[twon_to_index(numharm)];
    const int numrs = ffdot->numrs;
    const float *rowpows = ffdot->powers[ii][jj];
    const double zz = (ffdot->zlo + jj * (double) ACCEL_DZ) / (double) numharm;
    const double ww = (ffdot->wlo + ii * (double) ACCEL_DW) / (double) numharm;

    for (int kk = 0; kk < numrs; kk++) {
        const float pow = rowpows[kk];

        if (pow <= powcut)
            continue;
        if (ffdot->rlo + kk * (double) ACCEL_DR > obs->rhi)
            break;
        if (ws->numhits == ws->maxhits) {
            ws->maxhits *= 2;
            ws->hits = (accelhit *) realloc(ws->hits, ws->maxhits * sizeof(accelhit));
        }
        accelhit *hit = ws->hits + ws->numhits++;
        hit->pow = pow;
        hit->sig = candidate_sigma(pow, numharm, numindep);
        hit->numharm = numharm;
        hit->rr = (ffdot->rlo + kk * (double) ACCEL_DR) / (double) numharm;
        hit->zz = zz;
        hit->ww = ww;
    }
}


void search_ffdotpows(ffdotpows *ffdot, int numharm, accelobs *obs, accelwork *ws,
                      const unsigned char *need)
/* Append every power in ffdot above the stage's power cutoff to ws's    */
/* hits, in (w, z, r) order.  Almost no power passes, so a vectorized    */
/* pass first counts the hits in each (w, z) row, and only the rows with */
/* hits go through the scalar code.  insert_accelhits() then adds the    */
/* hits to the candidate list.  If need is not NULL, search only the     */
/* (w, z) rows ii, jj where need[ii * numzs + jj] is set.                */
{
    const float powcut = obs->powcut[twon_to_index(numharm)];

    for (int ii = 0; ii < ffdot->numws; ii++)
        for (int jj = 0; jj < ffdot->numzs; jj++)
            if ((!need || need[ii * ffdot->numzs + jj]) &&
                count_row_hits(ffdot->powers[ii][jj], ffdot->numrs, powcut))
                record_row_hits(ffdot, ii, jj, numharm, obs, ws);
}


static void add_search_ffdotpows(ffdotpows *fundamental, ffdotpows **subharmonics,
                                 int numharm, accelobs *obs, accelwork *ws,
                                 const signed char *top)
/* One harmonic-summing stage: add subharmonics[k], harmonic 2k+1 of     */
/* numharm (numharm / 2 of them), to the fundamental, then search it as   */
/* search_ffdotpows() does.  Row by row, so each row of the fundamental  */
/* takes all the adds and the threshold scan while it is in L1 cache.    */
/* The harmonics are added in the same order as one add per harmonic    */
/* would, so the sums are identical.  For top see search_block().        */
{
    const int stage = twon_to_index(numharm);
    const int numsubs = numharm / 2;
    const int numrs = fundamental->numrs, numzs = fundamental->numzs;
    const float powcut = obs->powcut[stage];
    int winds[ACCEL_MAXSTAGESUBS];

    if (numsubs > ACCEL_MAXSTAGESUBS) {
        fprintf(stderr, "add_search_ffdotpows: too many harmonics (%d)\n", numharm);
        exit(1);
    }
    for (int ii = 0; ii < fundamental->numws; ii++) {
        const int ww = fundamental->wlo + ii * ACCEL_DW;
        for (int ss = 0; ss < numsubs; ss++) {
            const double harm_fract = (double) (2 * ss + 1) / (double) numharm;
            const int subw = calc_required_w(harm_fract, ww);
            winds[ss] = index_from_w(subw, subharmonics[ss]->wlo);
        }
        for (int jj = 0; jj < numzs; jj++) {
            if (top && top[ii * numzs + jj] < stage)
                continue;
            float *outpows = fundamental->powers[ii][jj];
            for (int ss = 0; ss < numsubs; ss++) {
                const ffdotpows *sub = subharmonics[ss];
                add_gathered_row(outpows, sub->powers[winds[ss]][sub->zinds[jj]],
                                 sub->rinds, numrs);
            }
            if (count_row_hits(outpows, numrs, powcut))
                record_row_hits(fundamental, ii, jj, numharm, obs, ws);
        }
    }
}


int subharm_row(int numharm, int harmnum, int ii, int jj,
                const subharminfo *shi, const accelobs *obs)
/* The row of subharmonic harmnum/numharm that is added to row ii, jj  */
/* (w, z) of the fundamental, counted as iw * numkern_zdim + iz:  the  */
/* same one as add_search_ffdotpows() finds through winds and zinds.    */
{
    const double harm_fract = (double) harmnum / (double) numharm;
    const int subz = calc_required_z(harm_fract, obs->zlo + jj * (double) ACCEL_DZ);
    const int subw = calc_required_w(harm_fract, obs->wlo + ii * (double) ACCEL_DW);
    const int iz = index_from_z(subz, calc_required_z(harm_fract, obs->zlo));
    const int iw = index_from_w(subw, calc_required_w(harm_fract, obs->wlo));

    return iw * shi->numkern_zdim + iz;
}


void search_block(const signed char *top, double fullrlo, double fullrhi,
                  subharminfo **shis, accelobs *obs, accelwork *ws)
/* Search the block from fullrlo to fullrhi in the standard (not the       */
/* in-memory) mode, and append the hits to ws's.  If top is not NULL,      */
/* search only row ii, jj (w, z) up to stage top[ii * numz + jj] of the    */
/* harmonic summing, or not at all if that is negative.  GPU searches use  */
/* that:  if the rows and stages left out have no power above a cutoff,    */
/* the hits are the same, and in the same order, as without top.           */
{
    subharminfo *fund = &shis[0][0];
    const int numzs = fund->numkern_zdim, numws = fund->numkern_wdim;
    const int numrows = numws * numzs;
    int laststage = obs->numharmstages - 1;
    unsigned char *need = NULL;         /* the rows to compute, or NULL for all */
    ffdotpows *fundamental, *subharmonics[ACCEL_MAXSTAGESUBS];

    if (top) {
        need = (unsigned char *) malloc(numrows);
        laststage = 0;
        for (int ii = 0; ii < numrows; ii++) {
            need[ii] = (top[ii] >= 0);
            laststage = MAX(laststage, top[ii]);
        }
    }
    fundamental = subharm_fderivs_rows(1, 1, fullrlo, fullrhi, fund, obs, ws, need);
    search_ffdotpows(fundamental, 1, obs, ws, need);

    for (int stage = 1; stage <= laststage; stage++) {
        const int harmtosum = index_to_twon(stage);

        /* Compute all of the stage's subharmonics, then add them and search,
         * row by row */
        for (int harm = 1; harm < harmtosum; harm += 2) {
            subharminfo *shi = &shis[stage][harm - 1];
            if (top) {
                /* The subharmonic has at most as many rows as the fundamental */
                memset(need, 0, numrows);
                for (int ii = 0; ii < numrows; ii++)
                    if (top[ii] >= stage)
                        need[subharm_row(harmtosum, harm, ii / numzs, ii % numzs,
                                         shi, obs)] = 1;
            }
            subharmonics[harm / 2] = subharm_fderivs_rows(harmtosum, harm, fullrlo,
                                                          fullrhi, shi, obs, ws, need);
        }
        add_search_ffdotpows(fundamental, subharmonics, harmtosum, obs, ws, top);
    }
    free(need);
}


const accelhit *take_accelhits(accelwork *ws, int *numhits)
/* ws's hits, which the next search with ws overwrites */
{
    *numhits = ws->numhits;
    ws->numhits = 0;
    return ws->hits;
}


GSList *insert_accelhits(GSList *cands, accelwork *ws, accelobs *obs)
/* Add ws's hits to the candidate list, in the order they were found, */
/* write the ones that were added to the workfile, and clear them.    */
/* The list depends on insertion order, so blocks searched in         */
/* parallel must call this in block order.                            */
{
    for (int ii = 0; ii < ws->numhits; ii++) {
        const accelhit *hit = ws->hits + ii;
        int added = 0;

        cands = insert_new_accelcand(cands, hit->pow, hit->sig, hit->numharm,
                                     hit->rr, hit->zz, hit->ww, &added);
        if (added && !obs->dat_input) {
            fprintf(obs->workfile,
                    "%-7.2f  %-7.4f  %-2d  %-14.4f  %-14.9f  %-10.4f %-10.4f\n",
                    hit->pow, hit->sig, hit->numharm, hit->rr, hit->rr / obs->T,
                    hit->zz, hit->ww);
        }
    }
    ws->numhits = 0;
    return cands;
}


static fcomplex *norm_check_bins(accelobs *obs, long long *lo, long long *n)
/* The bins that the normalization check examines (from              */
/* fft_norm_check_range()).  vect_free() the result if obs->fftfile   */
/* is open (it was read from the file); otherwise it points into     */
/* obs->fft.                                                          */
{
    fft_norm_check_range(obs->numbins, lo, n);
    if (obs->fftfile == NULL)
        return obs->fft + *lo;
    fcomplex *amps = gen_cvect(*n > 0 ? *n : 1);
    chkfileseek(obs->fftfile, *lo, sizeof(fcomplex), SEEK_SET);
    chkfread(amps, sizeof(fcomplex), *n, obs->fftfile);
    return amps;
}


static void check_accel_normalization(accelobs *obs, const char *fname)
/* For -nonorm: warn if the input powers do not look normalized, and */
/* exit if they are off by more than 2x.                              */
{
    long long lo, n;
    fcomplex *amps = norm_check_bins(obs, &lo, &n);
    const char *effect = ", so every search power is off by\n  its square and the candidate sigmas are wrong.";
    const char *remedy = "Run PRESTO's rednoise on the FFT, or drop -nonorm.";
    fflush(stdout);
    int status = check_fft_normalization(amps, lo, n, fname, effect, remedy);
    if (obs->fftfile)
        vect_free(amps);
    if (status < 0)
        exit(1);
}


static int is_rednoised_name(const char *rootfilenm)
/* Does the file root end in "_red", as rednoise names its output? */
{
    const size_t len = strlen(rootfilenm);
    return len >= 4 && strcmp(rootfilenm + len - 4, "_red") == 0;
}


static double input_noise_scale(accelobs *obs)
/* The input's noise scale from the normalization check's bins (1 for */
/* normalized powers), or 0 if there are too few bins to tell.        */
{
    long long lo, n;
    fcomplex *amps = norm_check_bins(obs, &lo, &n);
    double ratio = (n < 100) ? 0.0 : fft_noise_scale(amps, n);
    if (obs->fftfile)
        vect_free(amps);
    return ratio;
}


void create_accelobs(accelobs *obs, infodata *idata, Cmdline *cmd, int usemmap)
{
    int ii, rootlen, input_shorts = 0;

    {
        int hassuffix = 0;
        char *suffix;

        hassuffix = split_root_suffix(cmd->argv[0], &(obs->rootfilenm), &suffix);
        if (hassuffix) {
            if (strcmp(suffix, "fft") != 0 &&
                strcmp(suffix, "dat") != 0 && strcmp(suffix, "sdat") != 0) {
                printf
                    ("\nInput file ('%s') must be an '.fft' or '.[s]dat' file!\n\n",
                     cmd->argv[0]);
                free(suffix);
                exit(0);
            }
            /* If the input file is a time series */
            if (strcmp(suffix, "dat") == 0 || strcmp(suffix, "sdat") == 0) {
                obs->dat_input = 1;
                obs->mmap_file = 0;
                if (strcmp(suffix, "sdat") == 0)
                    input_shorts = 1;
            } else {
                obs->dat_input = 0;
            }
            free(suffix);
        } else {
            printf("\nInput file ('%s') must be an '.fft' or '.[s]dat' file!\n\n",
                   cmd->argv[0]);
            exit(0);
        }
    }

    if (cmd->noharmpolishP)
        obs->use_harmonic_polishing = 0;
    else
        obs->use_harmonic_polishing = 1;        // now default

    /* Read the info file */

    readinf(idata, obs->rootfilenm);
    if (strlen(remove_whitespace(idata->object)) > 0) {
        printf("Analyzing %s data from '%s'.\n\n",
               remove_whitespace(idata->object), cmd->argv[0]);
    } else {
        printf("Analyzing data from '%s'.\n\n", cmd->argv[0]);
    }

    /* Prepare the input time series if required */

    if (obs->dat_input) {
        FILE *datfile;
        long long filelen;
        float *ftmp;

        printf("Reading and FFTing the time series...");
        fflush(NULL);
        datfile = chkfopen(cmd->argv[0], "rb");

        /* Check the length of the file to see if we can handle it */
        filelen = chkfilelen(datfile, sizeof(float));
        if (input_shorts)
            filelen *= 2;
        if (filelen > 67108864) {       /* Small since we need memory for the templates */
            printf
                ("\nThe input time series is too large.  Use 'realfft' first.\n\n");
            exit(0);
        }

        /* Read the time series into a temporary buffer */
        /* Note:  The padding allows us to search very short time series */
        /*        using correlations without having to worry about       */
        /*        accessing data before or after the valid FFT freqs.    */
        if (input_shorts) {
            short *stmp = gen_svect(filelen);
            ftmp = gen_fvect(filelen + 2 * ACCEL_PADDING);
            for (ii = 0; ii < ACCEL_PADDING; ii++) {
                ftmp[ii] = 0.0;
                ftmp[ii + filelen + ACCEL_PADDING] = 0.0;
            }
            chkfread(stmp, sizeof(short), filelen, datfile);
            for (ii = 0; ii < filelen; ii++)
                ftmp[ii + ACCEL_PADDING] = (float) stmp[ii];
            vect_free(stmp);
        } else {
            ftmp =
                read_float_file(datfile, -ACCEL_PADDING,
                                filelen + 2 * ACCEL_PADDING);
        }
        /* Now, offset the pointer so that we are pointing at the first */
        /* bits of valid data.                                          */
        ftmp += ACCEL_PADDING;
        fclose(datfile);

        /* FFT it */
        realfft(ftmp, filelen, -1);
        obs->fftfile = NULL;
        obs->fft = (fcomplex *) ftmp;
        obs->numbins = filelen / 2;
        printf("done.\n");

        /* De-redden it.  A signal that drifts over a good part of a median  */
        /* block raises the median, and so is divided by its own power.  The */
        /* blocks should therefore be several times longer than the largest  */
        /* drift, which is zmax bins, plus wmax/8 bins for a jerk search.    */
        /* Without accelerations, let the blocks grow logarithmically all    */
        /* the way to Nyquist, as this code always has (they stay < 100).    */
        printf("Removing red-noise...");
        {
            int maxblock = 200;
            double endfreq = 0.5 / idata->dt;

            if (cmd->zmax > 0 || cmd->wmaxP) {
                double drift = cmd->zmax + (cmd->wmaxP ? cmd->wmax / 8.0 : 0.0);

                maxblock = (int) (5.0 * drift);
                if (maxblock < 200)
                    maxblock = 200;
                if (maxblock > 1000)
                    maxblock = 1000;
                endfreq = 6.0;
            }
            deredden(obs->fft, obs->numbins, 6, maxblock, endfreq,
                     idata->dt * filelen);
        }
        printf("done.\n\n");
    }

    /* Open the FFT file if it exists appropriately */
    if (!obs->dat_input) {
        obs->fftfile = chkfopen(cmd->argv[0], "rb");
        obs->numbins = chkfilelen(obs->fftfile, sizeof(fcomplex));
        if (usemmap) {
            fclose(obs->fftfile);
            obs->fftfile = NULL;
            printf("Memory mapping the input FFT.  This may take a while...\n");
            obs->mmap_file = open(cmd->argv[0], O_RDONLY);
            if (obs->mmap_file == -1) {
                perror("\nError in open() in accel_utils.c");
                printf("\n");
                exit(-1);
            }
            obs->fft =
                (fcomplex *) mmap(0, sizeof(fcomplex) * obs->numbins, PROT_READ,
                                  MAP_SHARED, obs->mmap_file, 0);
            if (obs->fft == MAP_FAILED) {
                perror("\nError in mmap() in accel_utils.c");
                printf("Falling back to a non-mmaped approach\n");
                obs->fftfile = chkfopen(cmd->argv[0], "rb");
                obs->mmap_file = 0;
            }
        } else {
            obs->mmap_file = 0;
        }
    }

    /* Determine the other parameters */

    if (cmd->zmax % ACCEL_DZ)
        cmd->zmax = (cmd->zmax / ACCEL_DZ + 1) * ACCEL_DZ;
    obs->N = (long long) idata->N;
    if (cmd->nonormP) {
        if (cmd->photonP || cmd->locpowP || cmd->medianP) {
            printf("\n'-nonorm' cannot be combined with '-photon', '-locpow' or '-median'.  Exiting.\n\n");
            exit(1);
        }
    }
    if (cmd->photonP) {
        if (obs->mmap_file || obs->dat_input) {
            obs->nph = obs->fft[0].r;
        } else {
            obs->nph = get_numphotons(obs->fftfile);
        }
        printf("Normalizing powers using %.0f photons.\n\n", obs->nph);
    } else {
        obs->nph = 0.0;
        /* For short FFTs insure that we don't pick up the DC */
        /* or Nyquist component as part of the interpolation  */
        /* for higher frequencies.                            */
        if (cmd->nonormP) {
            obs->norm_type = 2;
            printf("Assuming the powers are already normalized (no block normalization).\n\n");
            check_accel_normalization(obs, cmd->argv[0]);
        } else if (cmd->locpowP) {
            obs->norm_type = 1;
            printf("Normalizing powers using local-power determination.\n\n");
        } else if (cmd->medianP) {
            obs->norm_type = 0;
            printf("Normalizing powers using median-blocks.\n\n");
        } else if (obs->dat_input || is_rednoised_name(obs->rootfilenm)) {
            // Rednoised input (or .dat input, which was dereddened above)
            // that passes the normalization check needs no block median,
            // which only adds scatter: it is searched as with -nonorm.
            const double ratio = input_noise_scale(obs);
            if (ratio > 0.0 && fft_noise_scale_ok(ratio)) {
                obs->norm_type = 2;
                printf("The input looks normalized (noise scale %.3f), so using no block\n"
                       "  normalization, as with -nonorm.  Use -median to force it.\n\n",
                       ratio);
            } else {
                obs->norm_type = 0;
                if (ratio > 0.0)
                    printf("Normalizing powers using median-blocks (the input's noise scale\n"
                           "  is %.3f, not within 10%% of 1, so it is not treated as\n"
                           "  normalized).\n\n", ratio);
                else
                    printf("Normalizing powers using median-blocks (default).\n\n");
            }
        } else {
            obs->norm_type = 0;
            printf("Normalizing powers using median-blocks (default).\n\n");
        }
        if (obs->dat_input) {
            obs->fft[0].r = 1.0;
            obs->fft[0].i = 1.0;
        }
    }
    obs->lobin = cmd->lobin;
    if (obs->lobin > 0) {
        obs->nph = 0.0;
        if (cmd->lobin > obs->numbins - 1) {
            printf("\n'lobin' is greater than the total number of\n");
            printf("   frequencies in the data set.  Exiting.\n\n");
            exit(1);
        }
    }
    if (cmd->numharm != 1 &&
        cmd->numharm != 2 &&
        cmd->numharm != 4 &&
        cmd->numharm != 8 && cmd->numharm != 16 && cmd->numharm != 32) {
        printf("\n'numharm' = %d must be a power-of-two!  Exiting\n\n",
               cmd->numharm);
        exit(1);
    }
    obs->numharmstages = twon_to_index(cmd->numharm) + 1;

    obs->dz = ACCEL_DZ;
    obs->numz = (cmd->zmax / ACCEL_DZ) * 2 + 1;

    /* Setting extra parameters for jerk search */
    if (cmd->wmaxP) {
        if (cmd->wmax % ACCEL_DW)
            cmd->wmax = (cmd->wmax / ACCEL_DW + 1) * ACCEL_DW;
        obs->whi = cmd->wmax;
        obs->wlo = -cmd->wmax;
        obs->dw = ACCEL_DW;
        obs->numw = (cmd->wmax / ACCEL_DW) * 2 + 1;
        if (cmd->wmax == 0.0)
            obs->numw = 0;
        printf("Jerk search enabled with maximum fdotdot wmax = %d\n", cmd->wmax);
    } else {
        obs->whi = 0.0;
        obs->wlo = 0.0;
        obs->dw = 0.0;
        obs->numw = 0;
    }

    /* Determine the output filenames */
    rootlen = strlen(obs->rootfilenm) + 45;
    obs->candnm = (char *) calloc(rootlen, 1);
    obs->accelnm = (char *) calloc(rootlen, 1);
    obs->workfilenm = (char *) calloc(rootlen, 1);
    if (obs->numw) {
        sprintf(obs->candnm, "%s_ACCEL_%d_JERK_%d.cand", obs->rootfilenm, cmd->zmax,
                cmd->wmax);
        sprintf(obs->accelnm, "%s_ACCEL_%d_JERK_%d", obs->rootfilenm, cmd->zmax,
                cmd->wmax);
        sprintf(obs->workfilenm, "%s_ACCEL_%d_JERK_%d.txtcand", obs->rootfilenm,
                cmd->zmax, cmd->wmax);
    } else {
        sprintf(obs->candnm, "%s_ACCEL_%d.cand", obs->rootfilenm, cmd->zmax);
        sprintf(obs->accelnm, "%s_ACCEL_%d", obs->rootfilenm, cmd->zmax);
        sprintf(obs->workfilenm, "%s_ACCEL_%d.txtcand", obs->rootfilenm, cmd->zmax);
    }
    if (!obs->dat_input)
        obs->workfile = chkfopen(obs->workfilenm, "w");

    obs->numbetween = ACCEL_NUMBETWEEN;
    obs->dt = idata->dt;
    obs->T = idata->dt * idata->N;
    /* -flo and -fhi have defaults, so floP and fhiP are always set.  */
    /* -rlo and -rhi have none, so if given they take precedence.     */
    /* The subharmonics only line up if the search starts on a whole  */
    /* bin, so round down.                                            */
    if (cmd->rloP)
        obs->rlo = floor(cmd->rlo);
    else
        obs->rlo = floor(cmd->flo * obs->T);
    if (obs->rlo < obs->lobin)
        obs->rlo = obs->lobin;
    if (obs->rlo > obs->numbins - 1) {
        printf("\nLow frequency to search ('%s') is greater than\n",
               cmd->rloP ? "rlo" : "flo");
        printf("   the highest available frequency.  Exiting.\n\n");
        exit(1);
    }
    if (cmd->rhiP)
        obs->highestbin = cmd->rhi;
    else
        obs->highestbin = ceil(cmd->fhi * obs->T);
    if (obs->highestbin > obs->numbins - 1)
        obs->highestbin = obs->numbins - 1;
    obs->rhi = obs->highestbin;
    if (obs->highestbin < obs->rlo) {
        printf("\nHigh frequency to search ('%s') is less than\n",
               cmd->rhiP ? "rhi" : "fhi");
        printf("   the lowest frequency to search ('%s').  Exiting.\n\n",
               cmd->rloP ? "rlo" : "flo");
        exit(1);
    }
    obs->dr = ACCEL_DR;
    obs->zhi = cmd->zmax;
    obs->zlo = -cmd->zmax;
    obs->sigma = cmd->sigma;
    obs->powcut = (float *) malloc(obs->numharmstages * sizeof(float));
    obs->numindep = (long long *) malloc(obs->numharmstages * sizeof(long long));
    /* The number of independent trials does not go down with the number of */
    /* harmonics summed:  the fundamental is searched in steps of 1/numharm  */
    /* bins, and each step brings in a new power at the highest harmonic.    */
    for (ii = 0; ii < obs->numharmstages; ii++) {
        if (obs->numz == 1 && obs->numw == 0)
            obs->numindep[ii] = (obs->rhi - obs->rlo);
        else if (obs->numz > 1 && obs->numw == 0)
            /* The numz+1 takes care of the small amount of  */
            /* search we get above zmax and below zmin.      */
            obs->numindep[ii] = (obs->rhi - obs->rlo) * (obs->numz + 1) *
                (obs->dz / 6.95);
        else
            /* The numw+1 takes care of the small amount of  */
            /* search we get above wmax and below wmin.      */
            obs->numindep[ii] = (obs->rhi - obs->rlo) *
                (obs->numz + 1) * (obs->dz / 6.95) *
                (obs->numw + 1) * (obs->dw / 44.2);
        obs->powcut[ii] = power_for_sigma(obs->sigma,
                                          index_to_twon(ii), obs->numindep[ii]);
    }
    obs->numzap = 0;
    /*
       if (zapfile!=NULL)
       obs->numzap = get_birdies(cmd->zapfile, obs->T, obs->baryv, 
       &(obs->lobins), &(obs->hibins));
       else
       obs->numzap = 0;
     */

    /* Determine corr_uselen from zmax and wmax */
    obs->maxkernlen =
        2 * ACCEL_NUMBETWEEN * w_resp_halfwidth(obs->zhi, obs->whi, LOWACC);
    obs->fftlen = fftlen_from_kernwidth(obs->maxkernlen);
    // Shorter fundamental FFTs are faster, but the block median then
    // spans fewer bins (numdata = fftlen / 2), so it is noisier.  With
    // -nonorm there is no block median: 1280 is the length that was
    // fastest, or close to it, for -zmax 50-100 and -wmax 200 searches on
    // both a Sapphire Rapids and a Skylake-SP Xeon (2026-11-16).  For
    // -zmax 0, 2048 stays ~3% faster.
    const int minfftlen = (obs->norm_type == 2 && cmd->zmax > 0) ? 1280 : 2048;
    if (obs->fftlen < minfftlen)
        obs->fftlen = minfftlen;
    obs->corr_uselen = obs->fftlen - obs->maxkernlen;
    // Make sure that obs->corr_uselen is an integer number of
    // full (i.e. un-interpolated) Fourier bins
    if (obs->corr_uselen % ACCEL_RDR)
        obs->corr_uselen = obs->corr_uselen / ACCEL_RDR * ACCEL_RDR;

    /* Can we perform the search in-core memory? */
    {
        long long memuse;
        double gb = (double) (1L << 30);

        // This is the size of powers covering the full f-dot-dot plane to search
        // Need the extra obs->corr_uselen since we generate the plane in blocks
        if (cmd->wmaxP) {
            memuse = sizeof(float) * (obs->highestbin + obs->corr_uselen)
                * obs->numbetween * obs->numz * obs->numw;
            printf("Full f-dot-dot volume would need %.2f GB: ",
                   (float) memuse / gb);
        } else {
            memuse = sizeof(float) * (obs->highestbin + obs->corr_uselen)
                * obs->numbetween * obs->numz;
            printf("Full f-fdot plane would need %.2f GB: ", (float) memuse / gb);
        }

        /* GPU searches always use the standard mode, and so does the CPU when
         * it takes over from a GPU, so that the candidates do not depend on that */
        const int wantinmem = !cmd->wmaxP && (memuse < MAXRAMUSE || cmd->inmemP);
        if (wantinmem && !cmd->gpuP) {
            printf("using in-memory accelsearch.\n\n");
            obs->inmem = 1;
            obs->ffdotplane = gen_fvect(memuse / sizeof(float));
        } else {
            printf("using standard accelsearch.\n\n");
            if (wantinmem)
                printf("Note:  without -gpu this search would be in-memory, and that sums\n"
                       "  slightly different powers.  So its candidates can differ.\n\n");
            obs->inmem = 0;
            obs->ffdotplane = NULL;
        }
    }
}


void free_accelobs(accelobs *obs)
{
    if (obs->mmap_file)
        close(obs->mmap_file);
    else if (obs->dat_input)
        free(obs->fft - ACCEL_PADDING / 2);
    else
        fclose(obs->fftfile);
    free(obs->powcut);
    free(obs->numindep);
    free(obs->rootfilenm);
    free(obs->candnm);
    free(obs->accelnm);
    free(obs->workfilenm);
    if (obs->numzap) {
        free(obs->lobins);
        free(obs->hibins);
    }
    if (obs->inmem) {
        vect_free(obs->ffdotplane);
    }
}
