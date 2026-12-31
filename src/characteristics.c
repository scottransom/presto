#include "presto.h"
#include <fenv.h>
#include <gsl/gsl_cdf.h>

double extended_equiv_gaussian_sigma(double logp);
double log_asymtotic_incomplete_gamma(double a, double z);
double log_asymtotic_gamma(double z);

float get_numphotons(FILE * file)
  /* Return the total number of photons in the FFT file      */
  /* i.e.  it returns the value of the 0th frequency bin.    */
  /* Arguments:                                              */
  /*   'file' is a pointer to the file you want to access.   */
{
    float nph;

    chkfileseek(file, 0, sizeof(fcomplex), SEEK_SET);
    chkfread(&nph, sizeof(float), 1, file);

    /* The following protects against pre-normalized time-series */

    if (nph <= 0)
        nph = 1.0;
    return nph;
}


/* The normalization check.  Normalized powers (e.g. from rednoise) are */
/* exponential with mean 1, so median/ln 2 should be 1.  Check a block  */
/* of bins away from the lowest frequencies, where leftover red noise    */
/* (rednoise's running median rests on few bins there) would raise      */
/* false alarms; the median shrugs off a pulsar or RFI in the block.    */
/* 10000 bins give a scatter of about 1.4% in the power, 0.7% in the    */
/* noise scale.                                                         */
#define NORM_CHECK_LO 10000     /* first bin checked */
#define NORM_CHECK_N 10000      /* bins checked */
#define NORM_CHECK_TOL 0.10     /* tolerated error in the noise scale */
#define NORM_CHECK_FATAL 2.0    /* noise scale off by more: refuse to search */

void fft_norm_check_range(long long numamps, long long *lo, long long *n)
/* The bins [*lo, *lo + *n) that check_fft_normalization() examines in */
/* an FFT of numamps complex bins, so callers reading from a file only */
/* need those.                                                          */
{
    *lo = NORM_CHECK_LO;
    *n = NORM_CHECK_N;
    if (numamps < *lo + *n) {   /* short FFT: the top half, at most n bins */
        *lo = numamps / 2;
        *n = numamps - *lo < *n ? numamps - *lo : *n;
    }
}

static int cmp_float(const void *a, const void *b)
{
    float x = *(const float *) a, y = *(const float *) b;
    return (x > y) - (x < y);
}

double fft_noise_scale(const fcomplex *amps, long long n)
/* The noise scale of the powers of amps[0..n) relative to normalized  */
/* powers: sqrt(median power / ln 2).  1 if n < 100 (too few to tell). */
{
    if (n < 100)
        return 1.0;
    float *pow = malloc(n * sizeof(float));
    for (long long i = 0; i < n; i++)
        pow[i] = amps[i].r * amps[i].r + amps[i].i * amps[i].i;
    qsort(pow, n, sizeof(float), cmp_float);
    const double med = n % 2 ? pow[n / 2] : 0.5 * (pow[n / 2 - 1] + pow[n / 2]);
    free(pow);
    return sqrt(med / M_LN2);
}

int fft_noise_scale_ok(double ratio)
/* Is a noise scale from fft_noise_scale() close enough to 1 to treat */
/* the powers as normalized?                                          */
{
    return fabs(ratio - 1.0) <= NORM_CHECK_TOL;
}

int check_fft_normalization(const fcomplex *amps, long long lo, long long n,
                            const char *fname, const char *effect,
                            const char *remedy)
/* Check that the powers of the complex bins amps[0..n) (bins lo to   */
/* lo+n-1 of the FFT, from fft_norm_check_range()) look normalized,   */
/* i.e. have median ln 2.  If not, print a warning to stderr naming   */
/* the file 'fname', how far off the noise scale is, then 'effect'    */
/* (the consequence, as a clause starting with ", and") and 'remedy'. */
/* Returns 1 if the powers look normalized (or n < 100), 0 if the     */
/* noise scale is off by up to NORM_CHECK_FATAL (a warning), and -1   */
/* if it is off by more (an error: the caller should not search, as   */
/* nearly every trial would pass its threshold).                      */
{
    if (n < 100)
        return 1;
    const double ratio = fft_noise_scale(amps, n);      /* (actual / assumed) */
    const double med = ratio * ratio * M_LN2;
    if (fft_noise_scale_ok(ratio))
        return 1;
    const int fatal = ratio > NORM_CHECK_FATAL || ratio < 1.0 / NORM_CHECK_FATAL;
    fprintf(stderr, "\n%s (%s): the Fourier powers do not look normalised: the noise\n"
            "  scale is ", fatal ? "ERROR" : "WARNING", fname);
    /* Quote a ratio, not a percentage, when it is far off: a 1000x error
     * would otherwise read like a 99.9% one. */
    if (ratio > 2.0 || ratio < 0.5)
        fprintf(stderr, "off by a factor of %.3g", ratio > 1.0 ? ratio : 1.0 / ratio);
    else
        fprintf(stderr, "%.1f%% too %s", 100.0 * fabs(ratio - 1.0),
                ratio > 1.0 ? "high" : "low");
    fprintf(stderr, "%s\n"
            "  Normalised powers have mean 1 (median ln 2 = 0.693); bins %lld-%lld have\n"
            "  median %.4g.  %s\n", effect, lo, lo + n - 1, med, remedy);
    if (fatal)
        fprintf(stderr, "  That is more than %gx off, so nearly every trial would pass the\n"
                "  threshold.  Exiting.\n", NORM_CHECK_FATAL);
    fprintf(stderr, "\n");
    return fatal ? -1 : 0;
}


double get_localpower(fcomplex * data, long numdata, double r)
  /* Return the local power level at specific FFT frequency.  */
  /* Arguments:                                               */
  /*   'data' is a pointer to a complex FFT.                  */
  /*   'numdata' is the number of complex points in 'data'.   */
  /*   'r' is the Fourier frequency in data that we want to   */
  /*      interpolate.                                        */
{
    double powargr, powargi, sum = 0.0;
    long ii, binsperside, lo1, lo2, hi1, hi2, intfreq, numsummed;

    intfreq = (long) floor(r);
    binsperside = NUMLOCPOWAVG / 2;

    /* Set the bounds of our summation */

    lo1 = intfreq - DELTAAVGBINS - binsperside + 1;
    hi1 = lo1 + binsperside;
    lo2 = intfreq + DELTAAVGBINS + 1;
    hi2 = lo2 + binsperside;

    /* Make sure we don't try to read non-existant data */

    if (lo1 < 0)
        lo1 = 0;
    if (lo2 < 0)
        lo2 = 0;
    if (hi1 < 0)
        hi1 = 0;
    if (hi2 < 0)
        hi2 = 0;
    if (lo1 > numdata)
        lo1 = numdata;
    if (lo2 > numdata)
        lo2 = numdata;
    if (hi1 > numdata)
        hi1 = numdata;
    if (hi2 > numdata)
        hi2 = numdata;

    /* Perform the summation */

    for (ii = lo1; ii < hi1; ii++)
        sum += POWER(data[ii].r, data[ii].i);
    for (ii = lo2; ii < hi2; ii++)
        sum += POWER(data[ii].r, data[ii].i);
    /* Fewer than NUMLOCPOWAVG bins are summed near the ends of the data */

    numsummed = (hi1 - lo1) + (hi2 - lo2);
    return numsummed ? sum / numsummed : 0.0;
}


double get_localpower3d(fcomplex * data, long numdata, double r, double z, double w)
  /* Return the local power level around a specific FFT           */
  /* frequency, f-dot, and f-dotdot.                              */
  /* Arguments:                                                   */
  /*   'data' is a pointer to a complex FFT.                      */
  /*   'numdata' is the number of complex points in 'data'.       */
  /*   'r' is the Fourier frequency in data that we want to       */
  /*      interpolate.                                            */
  /*   'z' is the Fourier Frequency derivative (# of bins the     */
  /*       signal smears over during the observation).            */
  /*   'w' is the Fourier Frequency 2nd derivative (change in the */
  /*       Fourier f-dot during the observation).                 */
{
    double powargr, powargi, sum = 0.0;
    double lo1, lo2, hi1, hi2, freq;
    int binsperside, kern_half_width, numsummed = 0;
    fcomplex ans;

    binsperside = NUMLOCPOWAVG / 2;
    kern_half_width = w_resp_halfwidth(z, w, LOWACC);

    /* Set the bounds of our summation */

    lo1 = r - DELTAAVGBINS - binsperside;
    hi1 = lo1 + binsperside;
    lo2 = r + DELTAAVGBINS;
    hi2 = lo2 + binsperside;

    /* Make sure we don't try to read non-existant data */

    if (lo1 < 0.0)
        lo1 = 0.0;
    if (lo2 < 0.0)
        lo2 = 0.0;
    if (hi1 < 0.0)
        hi1 = 0.0;
    if (hi2 < 0.0)
        hi2 = 0.0;
    if (lo1 > numdata)
        lo1 = (double) numdata;
    if (lo2 > numdata)
        lo2 = (double) numdata;
    if (hi1 > numdata)
        hi1 = (double) numdata;
    if (hi2 > numdata)
        hi2 = (double) numdata;

    /* Perform the summation */

    for (freq = lo1; freq < hi1; freq += 1.0) {
        rzw_interp(data, numdata, freq, z, w, kern_half_width, &ans);
        sum += POWER(ans.r, ans.i);
        numsummed++;
    }
    for (freq = lo2; freq < hi2; freq += 1.0) {
        rzw_interp(data, numdata, freq, z, w, kern_half_width, &ans);
        sum += POWER(ans.r, ans.i);
        numsummed++;
    }
    /* Fewer than NUMLOCPOWAVG bins are summed near the ends of the data */

    return numsummed ? sum / numsummed : 0.0;
}


void get_derivs3d(fcomplex * data, long numdata, double r,
                  double z, double w, double localpower, rderivs * result)
  /* Return an rderives structure that contains the power,      */
  /* phase, and their first and second derivatives at a point   */
  /* in the F/F-dot/F-dortdot volume.                           */
  /* Arguments:                                                 */
  /*   'data' is a pointer to a complex FFT.                    */
  /*   'numdata' is the number of complex points in 'data'.     */
  /*   'r' is the Fourier frequency in data that we want to     */
  /*      interpolate.                                          */
  /*   'z' is the Fourier Frequency derivative (# of bins the   */
  /*       signal smears over during the observation).          */
  /*   'w' is the Fourier Frequency 2nd derivative (change in   */
  /*       the Fourier f-dot during the observation).           */
  /*   'localpower' is the local power level around the signal. */
  /*   'result' is a pointer to an rderivs structure that will  */
  /*       contain the results.                                 */
{
    /* h = Length of delta for derivatives (See Num Recip p. 186)  */
    /* This is optimized for single precision powers and phases.   */

    double h = 0.003, twoh = 0.006, twohsqrd = 0.000036, f;
    double powargr, powargi, radargr, radargi, radtmp, pwr[5], phs[5];
    int ii, kern_half_width;
    fcomplex ans;

    /* Read the powers and phases: */

    kern_half_width = w_resp_halfwidth(z, w, HIGHACC);
    for (ii = 0, f = r - twoh; ii < 5; ii++, f += h) {
        rzw_interp(data, numdata, f, z, w, kern_half_width, &ans);
        pwr[ii] = POWER(ans.r, ans.i);
        phs[ii] = RADIAN_PHASE(ans.r, ans.i);
    }

    /* Ensure there are no discontinuities in the phase values: */

    for (ii = 0; ii < 4; ii++) {
        if (fabs(phs[ii + 1] - phs[ii]) > PI)
            phs[ii + 1] -= TWOPI;
    }

    /* Calculate the derivatives */

    result->pow = pwr[2];
    result->phs = phs[2];
    result->dpow = (pwr[3] - pwr[1]) / twoh;
    result->dphs = (phs[3] - phs[1]) / twoh;
    result->d2pow = (pwr[4] - 2.0 * pwr[2] + pwr[0]) / twohsqrd;
    result->d2phs = (phs[4] - 2.0 * phs[2] + phs[0]) / twohsqrd;
    result->locpow = localpower;
}


void calc_props(rderivs data, double r, double z, double w, fourierprops * result)
  /* Return a fourierprops structure that contains the various  */
  /* properties of a signal described by Middleditch, Deich,    */
  /* and Kulkarni in _Isolated_Pulsars_, 1993, p372.            */
  /* Arguments:                                                 */
  /*   'data' is a pointer to an rderivs structure containing   */
  /*       derivative information about the peak in question.   */
  /*   'r' is the Fourier frequency in data that we want to     */
  /*      interpolate.                                          */
  /*   'z' is the Fourier Frequency derivative (# of bins the   */
  /*       signal smears over during the observation).          */
  /*   'w' is the Fourier Frequency second derivative.          */
  /*   'result' is a pointer to an fourierprops structure that  */
  /*       will contain the results.                            */
{
    double tmppow, tmpd2pow;

    /* Protect against division-by-zero */
    if (fabs(data.pow) < DBLCORRECT) {
        printf("\n data.pow = %f (out-of-bounds) in calc_props().\n\n", data.pow);
        exit(-1);
    }
    if (data.locpow < DBLCORRECT) {
        printf("\n data.locpow = %f (out-of-bounds) in calc_props().\n\n",
               data.locpow);
        exit(-1);
    }
    /* Correct the power and its derivatives to the local power level */
    tmppow = data.pow / data.locpow;
    tmpd2pow = data.d2pow / data.locpow;
    /* Purity */
    result->pur = sqrt(1.5 * fabs(tmpd2pow) / tmppow) / PI;
    /* The following kludge 'fixes' a floating point exception */
    /* that is found (very rarely) on DEC Alphas               */
    if (fabs(tmppow) < DBLCORRECT)
        result->pur = 1.0;
    /* Purity error */
    result->purerr = 1.0 / (result->pur * sqrt(10.0 * tmppow));
    /* Fourier frequency */
    result->r = r;
    /* Fourier frequency error */
    result->rerr = 3.0 / (PI * result->pur * sqrt(6.0 * tmppow));
    /* Fourier frequency derivative (f-dot) */
    result->z = z;
    /* Fourier frequency derivative error */
    result->zerr =
        3.0 * sqrt(10.0) / (PI * result->pur * result->pur * sqrt(tmppow));
    /* Fourier frequency second derivative (f-dotdot) */
    result->w = w;
    /* Fourier frequency second derivative error */
    result->werr = 6.0 * sqrt(105.0) /
        (PI * result->pur * result->pur * result->pur * sqrt(tmppow));
    /* Normalized power */
    result->pow = tmppow;
    /* Normalized power error */
    result->powerr = sqrt(2.0 * tmppow);
    /* Signal significance in sigma */
    result->sig = sqrt(2.0 * tmppow - log(PI * tmppow));
    /* Raw power */
    result->rawpow = data.pow;
    /* Phase (radians) */
    result->phs = data.phs;
    /* Phase error (radians) */
    result->phserr = 1.0 / result->powerr;
    /* Centroid */
    result->cen = -data.dphs / TWOPI;
    /* Centroid error */
    result->cenerr = 1.0 / sqrt(24.0 * tmppow);
    /* Local power level */
    result->locpow = data.locpow;
}


void calc_binprops(fourierprops * props, double T, int lowbin,
                   int nfftbins, binaryprops * result)
  /* Return a binaryprops structure that contains the various     */
  /* estimates of the binary pulsar system from a mini-FFT.       */
  /* Arguments:                                                   */
  /*   'props' is a pointer to the candidate's fourierprops.      */
  /*   'T' is the total length (sec) of the original time series. */
  /*   'lowbin' is the Fourier bin number from the original FFT   */
  /*      the lowest bin in the mini-FFT.                         */
  /*   'nfftbins' is the number of bins in the mini-FFT.          */
  /*   'absnorm' is the value of the power normalization          */
  /*      constant for this mini-FFT.                             */
  /*   'result' is the returned binaryprops structure.            */
{
    if (T <= 0.0) {
        printf("\n T = %f (out-of-bounds) in calc_binprops().\n\n", T);
        exit(-1);
    }
    if (nfftbins <= 0) {
        printf("\n nfftbins = %d (out-of-bounds) in calc_binprops().\n\n", nfftbins);
        exit(-1);
    }
    /* Mini-FFT Raw power */
    result->pow = props->rawpow;
    /* Mini-FFT Raw power error */
    result->powerr = sqrt(2.0 * props->rawpow);
    /* # of bins in the Mini-FFT */
    result->nfftbins = nfftbins;
    /* Fourier bin number of the lowest freq bin Mini-FFT'd  */
    result->lowbin = lowbin;
    /* The following two are big assumptions... */
    /* Pulsar Fourier frequency estimate */
    result->rpsr = lowbin + props->cen * nfftbins;
    /* Pulsar Fourier frequency estimate error */
    result->rpsrerr = 2.0 * props->cenerr * nfftbins;
    /* Orbital frequency in bins */
    result->rbin = nfftbins / props->r;
    /* Orbital frequency error in bins */
    result->rbinerr = props->rerr * nfftbins / (props->r * props->r);
    /* Pulsar frequency estimate (hz) */
    result->fpsr = result->rpsr / T;
    /* Pulsar frequency estimate error (hz) */
    result->fpsrerr = result->rpsrerr / T;
    /* Pulsar period estimate (s) */
    result->ppsr = T / result->rpsr;
    /* Pulsar period estimate error (s) */
    result->ppsrerr = T * result->rpsrerr / (result->rpsr * result->rpsr);
    /* Orbital period (sec) */
    result->pbin = T / result->rbin;
    /* Orbital period error (sec) */
    result->pbinerr = T * props->rerr / nfftbins;
    /* The following four are big handwaves... */
    /* Phase modulation amplitude (radians) */
    result->z = 0.4 * nfftbins * props->pur / result->rbin;
    /* Phase modulation amplitude error (radians) */
    result->zerr = 2.0 * result->z *
        sqrt(pow(props->purerr / props->pur, 2.0) +
             pow(result->rbinerr / result->rbin, 2.0));
    /* Orbital semi-major axis estimate (lt-sec) */
    result->asinic = result->z / (result->fpsr * TWOPI);
    /* Orbital semi-major axis error estimate (lt-sec) */
    result->asinicerr = result->asinic *
        sqrt(pow(result->zerr / result->z, 2.0) +
             pow(result->fpsrerr / result->fpsr, 2.0));
    /* Mini-FFT bin where signal was detected */
    result->rdetect = props->r;
    /* Error in Mini-FFT bin where signal was detected */
    result->rdetecterr = props->rerr;
    /* Sigma of the Mini-FFT detection */
    result->sig = props->sig;
    /* Phase of the Mini-FFT detection (radians) */
    result->phs = props->phs;
    /* Phase error of the Mini-FFT signal */
    result->phserr = props->phserr;
    /* Purity of the Mini-FFT signal */
    result->pur = props->pur;
    /* Purity error of the Mini-FFT signal */
    result->purerr = props->purerr;
    /* Centroid of the Mini-FFT signal */
    result->cen = props->cen;
    /* Centroid error of the Mini-FFT signal */
    result->cenerr = props->cenerr;
}


void calc_rzwerrs(fourierprops * props, double T, rzwerrs * result)
  /* Calculate periods, frequencies, their derivatives        */
  /* and their errors.                                        */
  /* Arguments:                                               */
  /*   'props' is a pointer to a fourierprops structure.      */
  /*   'T' is the length of the data set in sec (i.e. N*dt).  */
  /*   'result' is a pointer to the returned rzwerrs struct.  */
{
    double tmp, T2, T3, r2, r4, z2, sr2, sz2;

    if (T <= 0.0) {
        printf("\n T = %f (out-of-bounds) in calc_rzwerrs().\n\n", T);
        exit(-1);
    }
    /* prep some useful values */

    T2 = T * T;
    T3 = T2 * T;
    r2 = props->r * props->r;
    sr2 = props->rerr * props->rerr;
    r4 = r2 * r2;
    z2 = props->z * props->z;
    sz2 = props->zerr * props->zerr;
    tmp = props->r * props->w - 3 * z2;

    /* Do the calculations */

    result->f = props->r / T;
    result->ferr = props->rerr / T;
    result->fd = props->z / T2;
    result->fderr = props->zerr / T2;
    result->fdd = props->w / T3;
    result->fdderr = props->werr / T3;
    result->p = T / props->r;
    result->perr = T * props->rerr / r2;
    result->pd = -props->z / r2;
    result->pderr = sqrt(4 * z2 * sr2 / (r4 * r2) + sz2 / r4);
    if (props->w == 0.0)
        result->pdd = 0.0;
    else
        result->pdd = (2 * z2 - props->r * props->w) / (T * r2 * props->r);
    result->pdderr = sqrt((props->werr * props->werr * r4 + 16 * sz2 * r2 +
                           4 * tmp * tmp * sr2) / (r4 * r4 * T2));
}


double extended_equiv_gaussian_sigma(double logp)
/*
  extended_equiv_gaussian_sigma(double logp):
      Return the equivalent gaussian sigma corresponding to the 
          natural log of the cumulative gaussian probability logp.
          In other words, return x, such that Q(x) = p, where Q(x)
          is the cumulative normal distribution.  This version uses
          the rational approximation from Abramowitz and Stegun,
          eqn 26.2.23.  Using the log(P) as input gives a much
          extended range.
*/
{
    double t, num, denom;

    t = sqrt(-2.0 * logp);
    num = 2.515517 + t * (0.802853 + t * 0.010328);
    denom = 1.0 + t * (1.432788 + t * (0.189269 + t * 0.001308));
    return t - num / denom;
}


double log_asymtotic_incomplete_gamma(double a, double z)
/*
  log_asymtotic_incomplete_gamma(double a, double z):
      Return the natural log of the incomplete gamma function in
          its asymtotic limit as z->infty.  This is from Abramowitz
          and Stegun eqn 6.5.32.
*/
{
    double x = 1.0, newxpart = 1.0, term = 1.0;
    int ii = 1;

    while (fabs(newxpart) > 1e-15) {
        term *= (a - ii);
        newxpart = term / pow(z, ii);
        x += newxpart;
        ii += 1;
    }
    return (a - 1.0) * log(z) - z + log(x);
}

double log_asymtotic_gamma(double z)
/*
  log_asymtotic_gamma(double z):
      Return the natural log of the gamma function in its asymtotic limit
          as z->infty.  This is from Abramowitz and Stegun eqn 6.1.41.
*/
{
    double x, y;

    x = (z - 0.5) * log(z) - z + 0.91893853320467267;
    y = 1.0 / (z * z);
    x += (((-5.9523809523809529e-4 * y
            + 7.9365079365079365079365e-4) * y
           - 2.7777777777777777777778e-3) * y + 8.3333333333333333333333e-2) / z;
    return x;
}


double equivalent_gaussian_sigma(double logp)
/* Return the approximate significance in Gaussian sigmas */
/* corresponding to a natural log probability logp        */
{
    double x;

    if (logp < -600.0) {
        x = extended_equiv_gaussian_sigma(logp);
    } else {
        x = gsl_cdf_gaussian_Qinv(exp(logp), 1.0);
    }
    return (x < 0.0) ? 0.0 : x;
}


double chi2_logp(double chi2, double dof)
/* Return the natural log probability corresponding to a chi^2 value */
/* of chi2 given dof degrees of freedom. */
{
    double logp, ptest;

    // GSL does set IEEE floating point exception flags!
    feclearexcept(FE_ALL_EXCEPT);
    if (chi2 <= 0.0) {
        return -INFINITY;
    }

    // The values to use expansion are from A & S 26.4.11, assuming
    // that we want to be well in the tails of the normal distribution.
    // SMR checked these criteria in March 2026. gsl_cdf_chisq_Q() does
    // well for all values of dof as long chi2 is below 1500-2000.
    if (chi2 > 1200.0 || (dof > 30 && chi2 > 100.0)) {
        // printf("Using asymtotic expansion...\n");
        // Use some asymtotic expansions for the chi^2 distribution
        //   this is eqn 26.4.19 of A & S
        logp = log_asymtotic_incomplete_gamma(0.5 * dof, 0.5 * chi2) -
            log_asymtotic_gamma(0.5 * dof);
        // Clear the IEEE exception
        feclearexcept(FE_ALL_EXCEPT);
    } else {
        ptest = gsl_cdf_chisq_Q(chi2, dof);
        // Check if the FE_UNDERFLOW flag is set
        //if (fetestexcept(FE_UNDERFLOW)) {
        //    puts("Warning: Floating-point underflow occurred.");
        //}
        logp = log(ptest);
    }
    return logp;
}


double chi2_sigma(double chi2, double dof)
/* Return the approximate significance in Gaussian sigmas        */
/* sigmas of a chi^2 value of chi2 given dof degrees of freedom. */
{
    double logp;

    if (chi2 <= 0.0) {
        return 0.0;
    }
    // Get the natural log probability
    logp = chi2_logp(chi2, dof);

    // Convert to sigma
    return equivalent_gaussian_sigma(logp);
}


double candidate_sigma(double power, int numsum, double numtrials)
/* Return the approximate significance in Gaussian       */
/* sigmas of a candidate of numsum summed powers,        */
/* taking into account the number of independent trials. */
{
    double logp, chi2, dof;

    if (power <= 0.0) {
        return 0.0;
    }
    // Get the natural log probability
    chi2 = 2.0 * power;
    dof = 2.0 * numsum;
    logp = chi2_logp(chi2, dof);

    // Correct for numtrials
    logp += log(numtrials);

    // Convert to sigma
    return equivalent_gaussian_sigma(logp);
}


double power_for_sigma(double sigma, int numsum, double numtrials)
/* Return the approximate summed power level required */
/* to get a Gaussian significance of 'sigma', taking  */
/* into account the number of independent trials.     */
{
    double q, chi2;

    q = gsl_cdf_gaussian_Q(sigma, 1.0) / numtrials;
    chi2 = gsl_cdf_chisq_Qinv(q, 2.0 * numsum);
    return 0.5 * chi2;
}


double chisqr(double *data, int numdata, double avg, double var)
/* Calculates the chi-square of the 'data' which has average */
/* 'avg', and variance 'var'.                                */
{
    double dtmp, chitmp, chixmeas = 0.0;
    int ii;

    for (ii = 0; ii < numdata; ii++) {
        dtmp = data[ii];
        chitmp = dtmp - avg;
        chixmeas += (chitmp * chitmp);
    }
    return chixmeas / var;
}


double z2n(double *data, int numdata, double var, int n)
/* Calculates the Z^2_n of the 'data' which has variance 'var'. */
/* In pure noise it follows a chi^2 distribution with 2n DOF.   */
{
    double dtmp, z2nmeas = 0.0;
    double ph;
    double dph = TWOPI / numdata;
    int ii, kk;

    for (kk = 1; kk <= n; kk++){
      double A = 0.0, B = 0.0;
      for (ii = 0; ii < numdata; ii++) {
          dtmp = data[ii];
          ph = ii * dph;
          A += dtmp * cos(kk * ph);
          B += dtmp * sin(kk * ph);
      }
      z2nmeas += A * A + B * B;
    }
    return 2.0 * z2nmeas / numdata / var;
}


void switch_f_and_p(double in, double ind, double indd,
                    double *out, double *outd, double *outdd)
/* Convert p, p-dot, and p-dotdot into f, f-dot, */
/* and f-dotdot or vise-versa.                   */
{
    double dtmp;

    *out = 1.0 / in;
    dtmp = in * in;
    if (ind == 0.0)
        *outd = 0.0;
    else
        *outd = -ind / dtmp;
    if (indd == 0.0)
        *outdd = 0.0;
    else
        *outdd = 2.0 * ind * ind / (dtmp * in) - indd / dtmp;
}


/* Optional non-macro definitions of power and phase */
/*

__inline__ double POWER(double rl, double im)
{
  return rl * rl + im * im;
}


__inline__ double PHASE(double rl, double im)
{
  double temp;

  temp = 57.2957795130823208 * atan2(im, rl);
  return (temp > 0.0) ? temp : temp + 360.0;
}


double RADIAN_PHASE(double rl, double im)
{
  double temp;

  temp = atan2(im, rl);
  return (temp > 0.0) ? temp : temp + TWOPI;
}

*/
