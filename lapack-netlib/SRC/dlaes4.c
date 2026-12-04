#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <complex.h>
#ifdef complex
#undef complex
#endif
#ifdef I
#undef I
#endif

#if defined(_WIN64)
typedef long long BLASLONG;
typedef unsigned long long BLASULONG;
#else
typedef long BLASLONG;
typedef unsigned long BLASULONG;
#endif

#ifdef LAPACK_ILP64
typedef BLASLONG blasint;
#if defined(_WIN64)
#define blasabs(x) llabs(x)
#else
#define blasabs(x) labs(x)
#endif
#else
typedef int blasint;
#define blasabs(x) abs(x)
#endif

typedef blasint integer;

typedef unsigned int uinteger;
typedef char *address;
typedef short int shortint;
typedef float real;
typedef double doublereal;
typedef int logical;
typedef short int shortlogical;
typedef char logical1;
typedef char integer1;

#define TRUE_ (1)
#define FALSE_ (0)

/* Extern is for use with -E */
#ifndef Extern
#define Extern extern
#endif


#define VOID void

union Multitype {	/* for multiple entry points */
	integer1 g;
	shortint h;
	integer i;
	/* longint j; */
	real r;
	doublereal d;
	complex c;
	doublecomplex z;
	};

typedef union Multitype Multitype;

struct Vardesc {	/* for Namelist */
	char *name;
	char *addr;
	ftnlen *dims;
	int  type;
	};
typedef struct Vardesc Vardesc;

struct Namelist {
	char *name;
	Vardesc **vars;
	int nvars;
	};
typedef struct Namelist Namelist;

#define abs(x) ((x) >= 0 ? (x) : -(x))
#define dabs(x) (fabs(x))
#define f2cmin(a,b) ((a) <= (b) ? (a) : (b))
#define f2cmax(a,b) ((a) >= (b) ? (a) : (b))
#define dmin(a,b) (f2cmin(a,b))
#define dmax(a,b) (f2cmax(a,b))
#define bit_test(a,b)	((a) >> (b) & 1)
#define bit_clear(a,b)	((a) & ~((uinteger)1 << (b)))
#define bit_set(a,b)	((a) |  ((uinteger)1 << (b)))

#define abort_() { sig_die("Fortran abort routine called", 1); }
#define d_abs(x) (fabs(*(x)))
#define d_acos(x) (acos(*(x)))
#define d_asin(x) (asin(*(x)))
#define d_atan(x) (atan(*(x)))
#define d_atn2(x, y) (atan2(*(x),*(y)))
#define d_cos(x) (cos(*(x)))
#define d_cosh(x) (cosh(*(x)))
#define d_dim(__a, __b) ( *(__a) > *(__b) ? *(__a) - *(__b) : 0.0 )
#define d_exp(x) (exp(*(x)))
#define d_int(__x) (*(__x)>0 ? floor(*(__x)) : -floor(- *(__x)))
#define r_int(__x) (*(__x)>0 ? floor(*(__x)) : -floor(- *(__x)))
#define d_lg10(x) ( 0.43429448190325182765 * log(*(x)) )
#define r_lg10(x) ( 0.43429448190325182765 * log(*(x)) )
#define d_log(x) (log(*(x)))
#define d_mod(x, y) (fmod(*(x), *(y)))
#define u_nint(__x) ((__x)>=0 ? floor((__x) + .5) : -floor(.5 - (__x)))
#define d_nint(x) u_nint(*(x))
#define u_sign(__a,__b) ((__b) >= 0 ? ((__a) >= 0 ? (__a) : -(__a)) : -((__a) >= 0 ? (__a) : -(__a)))
#define d_sign(a,b) u_sign(*(a),*(b))
#define r_sign(a,b) u_sign(*(a),*(b))
#define d_sin(x) (sin(*(x)))
#define d_sinh(x) (sinh(*(x)))
#define d_sqrt(x) (sqrt(*(x)))
#define d_tan(x) (tan(*(x)))
#define d_tanh(x) (tanh(*(x)))
#define i_abs(x) abs(*(x))
#define i_dnnt(x) ((integer)u_nint(*(x)))
#define i_len(s, n) (n)
#define i_nint(x) ((integer)u_nint(*(x)))
#define i_sign(a,b) ((integer)u_sign((integer)*(a),(integer)*(b)))
#define pow_dd(ap, bp) ( pow(*(ap), *(bp)))
#define pow_si(B,E) spow_ui(*(B),*(E))
#define pow_ri(B,E) spow_ui(*(B),*(E))
#define pow_di(B,E) dpow_ui(*(B),*(E))
#define s_cat(lpp, rpp, rnp, np, llp) { 	ftnlen i, nc, ll; char *f__rp, *lp; 	ll = (llp); lp = (lpp); 	for(i=0; i < (int)*(np); ++i) {         	nc = ll; 	        if((rnp)[i] < nc) nc = (rnp)[i]; 	        ll -= nc;         	f__rp = (rpp)[i]; 	        while(--nc >= 0) *lp++ = *(f__rp)++;         } 	while(--ll >= 0) *lp++ = ' '; }
#define s_cmp(a,b,c,d) ((integer)strncmp((a),(b),f2cmin((c),(d))))
#define s_copy(A,B,C,D) { int __i,__m; for (__i=0, __m=f2cmin((C),(D)); __i<__m && (B)[__i] != 0; ++__i) (A)[__i] = (B)[__i]; }
#define sig_die(s, kill) { exit(1); }
#define s_stop(s, n) {exit(0);}
#define myexit_() break;
#define mycycle_() continue;
#define myceiling_(w) {ceil(w)}
#define myhuge_(w) {HUGE_VAL}
//static float myhuge_(float *w) {return(HUGE_VALF);}
#define myscale(w,i) {w*2**i}
//#define mymaxloc_(w,s,e,n) {if (sizeof(*(w)) == sizeof(double)) dmaxloc_((w),*(s),*(e),n); else dmaxloc_((w),*(s),*(e),n);}
#define mymaxloc_(w,s,e,n) dmaxloc_(w,*(s),*(e),n)


/* > \brief \b DLAES4 regenerates one secular eigenvector from a DLAES1 */
/* > merge record (used by DSTEDS). */

/*  =========== DOCUMENTATION =========== */

/* Online html documentation available at */
/*            http://www.netlib.org/lapack/explore-html/ */

/*  Definition: */
/*  =========== */

/*       SUBROUTINE DLAES4( K, J, DLAMBDA, W, TAU, NEAR, S ) */

/*       INTEGER            J, K */
/*       DOUBLE PRECISION   DLAMBDA( * ), NEAR( 2, * ), S( * ), TAU( * ), */
/*      $                   W( * ) */


/* > \par Purpose: */
/*  ============= */
/* > */
/* > \verbatim */
/* > */
/* > DLAES4 forms column J of the K-by-K secular eigenvector matrix of a */
/* > merge recorded by DLAES1 (K >= 3), exactly as DLAED9_BR forms it to */
/* > update the boundary rows: */
/* > */
/* >    S(i) = W(i) / delta(i),   S = S / || S ||_2, */
/* > */
/* > with W the Lowner-corrected weights and delta(i) = DLAMBDA(i) - */
/* > lambda_J in the pole-relative representation of DLAED4_BR: */
/* > lambda_J = DLAMBDA(IORG) + TAU(J), where IORG = J if TAU(J) >= 0, */
/* > IORG = J+1 otherwise, IORG = K for J = K; the two pole-adjacent */
/* > differences are taken from NEAR(1:2,J). */
/* > \endverbatim */

/*  Arguments: */
/*  ========== */

/* > \param[in] K       Active dimension, K >= 3. */
/* > \param[in] J       Column index, 1 <= J <= K. */
/* > \param[in] DLAMBDA Active poles, dimension (K). */
/* > \param[in] W       Corrected weights, dimension (K). */
/* > \param[in] TAU     Root offsets, dimension (K). */
/* > \param[in] NEAR    Pole-adjacent differences, dimension (2,K). */
/* > \param[out] S      Column J, dimension (K). */

/* > \ingroup steds */

/* > \par Contributors: */
/*  ================== */
/* > */
/* > Ruixin Jiang and Shaoshuai Zhang, University of Electronic Science */
/* > and Technology of China */

/*  ===================================================================== */
/* Subroutine */ void dlaes4_(integer *k, integer *j, doublereal *dlambda, 
	doublereal *w, doublereal *tau, doublereal *near__, doublereal *s)
{
    /* System generated locals */
    integer i__1;

    /* Local variables */
    integer i__, n1, n2;
    doublereal dlt;
    integer iorg;
    doublereal temp;



/*  ===================================================================== */


    /* Parameter adjustments */
    --s;
    near__ -= 3;
    --tau;
    --w;
    --dlambda;

    /* Function Body */
    if (*j == *k) {
	iorg = *k;
	n1 = *k - 1;
	n2 = *k;
    } else if (tau[*j] >= 0.) {
	iorg = *j;
	n1 = *j;
	n2 = *j + 1;
    } else {
	iorg = *j + 1;
	n1 = *j;
	n2 = *j + 1;
    }
    temp = 0.;
    i__1 = *k;
    for (i__ = 1; i__ <= i__1; ++i__) {
	if (i__ == n1) {
	    dlt = w[i__] / near__[(*j << 1) + 1];
	} else if (i__ == n2) {
	    dlt = w[i__] / near__[(*j << 1) + 2];
	} else {
	    dlt = w[i__] / (dlambda[i__] - dlambda[iorg] - tau[*j]);
	}
	temp += dlt * dlt;
	s[i__] = dlt;
/* L10: */
    }
    temp = sqrt(temp);
    i__1 = *k;
    for (i__ = 1; i__ <= i__1; ++i__) {
	s[i__] /= temp;
/* L20: */
    }
    return 0;

/*     End of DLAES4 */

} /* dlaes4_ */

