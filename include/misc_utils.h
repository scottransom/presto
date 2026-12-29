#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <unistd.h>
#include "vectors.h"

long long next2_to_n(long long x);
/* Return the first value of 2^n >= x */

int is_power_of_10(long long n);
/* Check whether n is a power of 10 or not.  Return 0 or 1 */

long long choose_good_N(long long orig_N);
// Choose a time series length that is larger than the input value but
// that is highly factorable.

float invsqrtf(float x);
// See http://en.wikipedia.org/wiki/Fast_inverse_square_root

long deredden(fcomplex *fft, long numbins, int startwidth, int endwidth,
              double endfreq, double T);
/* Remove red noise, in place, from an in-core array of numbins complex     */
/* Fourier amplitudes.  The running-median window grows logarithmically     */
/* with frequency, from startwidth bins near DC to endwidth bins by endfreq */
/* Hz.  T is the length of the original time series in seconds (i.e. N*dt). */
/* Returns the number of bins processed, or -1 on error.                    */

long deredden_file(FILE *infile, FILE *outfile, long numbins, int startwidth,
                   int endwidth, double endfreq, double T);
/* The same as deredden(), but streaming numbins complex amplitudes from    */
/* infile to outfile so that files larger than memory can be processed.     */
/* The two may be the same FILE * (opened for update, i.e. "rb+"), in which */
/* case the amplitudes are dereddened in place -- the algorithm never       */
/* writes a bin that it has not already read.                              */

float beam_halfwidth(float freq, float dish_diam);
// Return the beam halfwidth in arcsec when freq
// is in MHz and dish_diam is in meters

#define DEFAULT_BEAM_FWHM_ARCSEC 1800.0
// The beam diameter (arcsec) assumed when a data file doesn't give one.
// 30 arcmin covers most telescope beams; the catalogue pulsars are sparse
// enough that matching candidates to them over a beam this size seldom
// gives a false match.

double telescope_dish_diam(const char *telescope);
// Return the (illuminated) dish diameter in meters of the named telescope
// (case and surrounding whitespace are ignored), or 0.0 if it is unknown
// or is not a dish (e.g. an aperture array such as LOFAR).

double cal_to_mjd(int year, int month, int day, int *status);
// Convert a Gregorian calendar date to the MJD at 0h.  *status is set
// from ERFA's eraCal2jd():  0 = OK, -1 = bad year, -2 = bad month,
// -3 = bad day (MJD still computed).

void mjd_to_datestr(double mjd, char *datestr);
// Convert an MJD to a PSRFITS-style DATEOBS, 'YYYY-MM-DDThh:mm:ss.ssss'.
// The time is rounded to 0.1 ms first, so 60 s carries into the next
// minute (and day, if need be).  datestr must hold at least 25 chars.

int gcd(int a, int b);
/* Return the greatest common divisor of a and b */

char *presto_data_path(const char *filename);
/* Return a malloc'd absolute path to a PRESTO runtime data file (e.g.       */
/* "pulsars.cat").  Searches $PRESTO/lib, the compiled-in install datadir    */
/* <prefix>/share/presto, and a datadir derived from the running            */
/* executable, returning the first that exists.  The caller must free() it.  */

char *presto_data_writepath(const char *filename);
/* Return a malloc'd absolute path naming where a PRESTO data file should be  */
/* written: $PRESTO/lib if set, else the compiled-in <prefix>/share/presto.   */
/* The caller must free() the result.                                        */

char *rmtrail(char *str);
/* Removes trailing space from a string */
 
char *rmlead(char *str);
/* Removes leading space from a string */

char *strlower(char *str);
/* Convert a string to lower case */

char *remove_whitespace(char *str);
/* Remove leading and trailing space from a string */

void split_path_file(char *input, char **path, char **file);
/* This routine splits an input string into a path and */
/* a filename.  Since is allocates the memory for the  */
/* path and filename dynamically, the calling program  */
/* must free both "path" and "file".                   */

int split_root_suffix(char *input, char **root, char **suffix);
/* This routine splits an input string into a root name */
/* + suffix.  Since is allocates the memory for the     */
/* root and suffix dynamically, the calling program     */
/* must free both "root" and "suffix".                  */
/* If the routine finds a suffix, it returns 1, else 0. */

void strtofilename(char *string);
/* Trim spaces off the end of *input and convert */
/* all other spaces into underscores.            */

void telescope_to_tempocode(char *inname, char *outname, char*obscode);
// Return the 2 character TEMPO string for an observatory
// whose name is in the string "inname".  Return a nice
// name in "outname".

float *gen_freqs(long numfreqs, double lof, double df);
/* This routine generates a float vector of length numfreqs */
/* with values set to lof, lof+df, lof+2df, ...             */
/* It is normally used when generating a list of freqs      */
/* for an x-y plot of spectral data.                        */

double *gen_dfreqs(long numfreqs, double lof, double df);
/* This routine generates a double vector of length numfreqs */
/* with values set to lof, lof+df, lof+2df, ...              */
/* It is normally used when generating a list of freqs       */
/* for an x-y plot of spectral data.                         */

void i_to_n(int n, double *rl, double *im);
/* Return the real and imaginary portions of i^n */

void rotate_1d(float *data, long numbins, long bins_to_left);
/* Rotates a vector by bins_to_left places to the left.    */
/* numbins is the number of FLOATING points to move.       */

void frotate(float *data, long numbins, float bins_to_left);
/* Rotates a vector by bins_to_left places to the left.    */
/* numbins is the number of FLOATING points to move.       */

void drotate_1d(double *data, long numbins, long bins_to_left);
/* Rotates a vector by bins_to_left places to the left.    */
/* numbins is the number of DOUBLE points to move.         */

void drotate(double *data, long numbins, double bins_to_left);
/* Rotates a vector by bins_to_left places to the left.    */
/* numbins is the number of DOUBLE points to move.         */

void stats(float *x, int n, double *mean, double *var, 
	   double *skew, double *kurt);
/* For a floating point vector, *x, of length n, this routine  */
/* returns the mean, variance, skewness, and kurtosis of *x.   */

void dstats(double *x, int n, double *mean, double *var, 
	    double *skew, double *kurt);
/* For a double precision vector, *x, of length n, this routine  */
/* returns the mean, variance, skewness, and kurtosis of *x.     */

void avg_var(float *x, int n, double *mean, double *var);
/* For a float vector, *x, of length n, this routine  */
/* returns the mean and variance of *x.               */

void davg_dvar(double *x, int n, double *mean, double *var);
/* For a double vector, *x, of length n, this routine  */
/* returns the mean and variance of *x.                */

static inline void update_stats(long N, double x, double *min, double *max,
                              double *avg, double *var)
/* Update time series statistics using one-pass technique */
{
    double dev;
    /* Check the max and min values */
    if (x > *max) *max = x;
    if (x < *min) *min = x;
    /* Use clever single pass mean and variance calculation */
    dev = x - *avg;
    *avg += dev / (N + 1.0);
    *var += dev * (x - *avg);
}

/* Bytes ra_dec_to_string() may write, including the terminating NUL. */
/* '-dd:mm:ss.ssss' needs 15; prepfold's .pfd rastr/decstr hold 16.    */
#define RADEC_STRLEN 16

void ra_dec_to_string(char *radec, int h_or_d, int m, double s);
/* Return a properly formatted string containing RA or DEC values   */
/*   radec is a string with J2000 RA  in the format 'hh:mm:ss.ssss' */
/*   or a string with J2000 DEC in the format 'dd:mm:ss.ssss'       */
/*   radec must hold at least RADEC_STRLEN chars.  Out-of-range     */
/*   values are truncated to fit rather than overflowing it.        */

void ra_dec_from_string(char *radec, int *h_or_d, int *m, double *s);
/* Return a values for hours or degrees, minutes and seconds        */
/* given a properly formatted RA or DEC string.                     */
/*   radec is a string with J2000 RA  in the format 'hh:mm:ss.ssss' */
/*   or a string with J2000 DEC in the format 'dd:mm:ss.ssss'       */

double hms2hours(int hours, int min, double sec);
/* Convert hours, minutes, and seconds of time to hours */

double dms2rad(int deg, int min, double sec);
/* Convert degrees, minutes, and seconds of arc to radians */

double hms2rad(int hour, int min, double sec);
/* Convert hours, minutes, and seconds of arc to radians */

void hours2hms(double hours, int *h, int *m, double *s);
/* Convert decimal hours to hours, minutes, and seconds */

void deg2dms(double degrees, int *d, int *m, double *s);
/* Convert decimal degrees to degrees, minutes, and seconds */

double sphere_ang_diff(double ra1, double dec1, double ra2, double dec2);
/* Returns the angular difference in radians between two sets */
/* of RA and DEC (in radians).                                */

double mjd_sec_diff(int int1, double frac1, int int2, double frac2);
/* Return the difference in seconds between two MJDs (1 - 2) */

void get_username(char *name, size_t len);
/* Put the login name of the effective user in 'name' (at most len    */
/* chars, including the '\0').  A user ID with no password entry, as  */
/* in a container run with the host's user ID, gives "UID <number>".  */

int move_file(const char *from, const char *to);
/* Move (rename) file 'from' to 'to', copying it if they are on       */
/* different filesystems.  Returns 0 on success, -1 (errno set).      */

/* PGPLOT keeps at most this many characters of a plot's file name    */
/* and silently drops the rest.                                       */
#define PGPLOT_MAXFILENM 90

char *pgplot_device(const char *device, char **tmpfile);
/* Return a malloc'd copy of the PGPLOT 'device' ("file/TYPE") to     */
/* pass to cpgopen().  If its file name is too long for PGPLOT, the   */
/* copy names a short temporary file instead, whose name goes in      */
/* *tmpfile (else *tmpfile = NULL).  After cpgclos(), call            */
/* pgplot_device_done() to move it to the name 'device' gives.        */

int pgplot_device_done(const char *device, char **tmpfile);
/* Move *tmpfile (from pgplot_device()) to the file named in 'device' */
/* and free it.  Does nothing if *tmpfile is NULL.  Returns 0, or -1  */
/* (with a message) if the move failed.                               */
