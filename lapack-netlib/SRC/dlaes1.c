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


/* Table of constant values */

static integer c__2 = 2;
static integer c__1 = 1;
static integer c_n1 = -1;

/* > \brief \b DLAES1 merges two subproblems of the boundary-row DC tree */
/* > and records the merge transform (used by DSTEDS). */

/*  =========== DOCUMENTATION =========== */

/* Online html documentation available at */
/*            http://www.netlib.org/lapack/explore-html/ */

/*  Definition: */
/*  =========== */

/*       SUBROUTINE DLAES1( N, CUTPNT, D, INDXQ, RHO, BLO, BHI, K, NGIV, */
/*                          IREC, LIREC, LIU, DREC, LDREC, LDU, WORK, */
/*                          IWORK, INFO ) */

/*       INTEGER            CUTPNT, INFO, K, LDREC, LDU, LIREC, LIU, N, */
/*      $                   NGIV */
/*       DOUBLE PRECISION   RHO */
/*       INTEGER            INDXQ( * ), IREC( * ), IWORK( * ) */
/*       DOUBLE PRECISION   BHI( * ), BLO( * ), D( * ), DREC( * ), */
/*      $                   WORK( * ) */


/* > \par Purpose: */
/*  ============= */
/* > */
/* > \verbatim */
/* > */
/* > DLAES1 performs one merge of the values-only boundary-row divide */
/* > and conquer method of DSTEBR (it calls DLAED8_BR and DLAED9_BR in */
/* > the same way as DLAED7_BR does with two boundary rows) and, in */
/* > addition, records the merge transform W_v so that DSTEDS can later */
/* > apply it to selected eigenvector coefficients (see DLAES3): */
/* > */
/* >    X_v = diag( X_L, X_R ) * W_v, */
/* >    W_v = G_1 * ... * G_NGIV * PI * diag( Y, I_{N-K} ), */
/* > */
/* > where G_i are the deflation rotations of DLAED8_BR, PI(PERM(j),j)=1 */
/* > and Y is the K-by-K secular eigenvector matrix built by DLAED9_BR */
/* > from the Lowner-corrected weights. */
/* > */
/* > Unlike DLAED7_BR, the root merge is also processed with two */
/* > boundary rows, so that the corrected weights and the root */
/* > representation (TAU, NEAR) are available for the root as well. */
/* > */
/* > The record is */
/* >    IREC:  PERM(N), GIVCOL(2,NGIV) */
/* >    DREC:  GIVNUM(2,NGIV), followed by */
/* >           K >= 3: DLAMBDA(K), W(K) (corrected), TAU(K), NEAR(2,K) */
/* >           K <= 2: DLAMBDA(K), W(K) (input to DLAED4), RHO */
/* > \endverbatim */

/*  Arguments: */
/*  ========== */

/* > \param[in] N */
/* >          The order of the merged problem. */
/* > \param[in] CUTPNT */
/* >          The order of the left subproblem. */
/* > \param[in,out] D */
/* >          On entry the eigenvalues of the two subproblems, each in */
/* >          its internal order; on exit those of the merged problem in */
/* >          internal order (active roots, then deflated values). */
/* > \param[in,out] INDXQ */
/* >          On entry the sorting permutations of the two subproblems */
/* >          (local numbering); on exit the one of the merged problem. */
/* > \param[in] RHO */
/* >          The off-diagonal element at the cut. */
/* > \param[in,out] BLO */
/* >          First boundary rows of the children / of the merged node. */
/* > \param[in,out] BHI */
/* >          Last boundary rows of the children / of the merged node. */
/* > \param[out] K */
/* >          The number of non-deflated eigenvalues. */
/* > \param[out] NGIV */
/* >          The number of deflation rotations. */
/* > \param[out] IREC */
/* >          Integer record, dimension (LIREC), LIREC >= 3*N. */
/* > \param[in] LIREC */
/* > \param[out] LIU */
/* >          The number of entries of IREC used. */
/* > \param[out] DREC */
/* >          Real record, dimension (LDREC), LDREC >= 7*N. */
/* > \param[in] LDREC */
/* > \param[out] LDU */
/* >          The number of entries of DREC used. */
/* > \param[out] WORK */
/* >          Dimension (13*N). */
/* > \param[out] IWORK */
/* >          Dimension (2*N). */
/* > \param[out] INFO */
/* >          = 0: success; > 0: DLAED4 failed; -1: record too small. */

/* > \ingroup steds */

/* > \par Contributors: */
/*  ================== */
/* > */
/* > Ruixin Jiang and Shaoshuai Zhang, University of Electronic Science */
/* > and Technology of China */

/*  ===================================================================== */
/* Subroutine */ void dlaes1_(integer *n, integer *cutpnt, doublereal *d__, 
	integer *indxq, doublereal *rho, doublereal *blo, doublereal *bhi, 
	integer *k, integer *ngiv, integer *irec, integer *lirec, integer *
	liu, doublereal *drec, integer *ldrec, integer *ldu, doublereal *work,
	 integer *iwork, integer *info)
{
    /* System generated locals */
    integer i__1;

    /* Local variables */
    extern /* Subroutine */ void dlaed8_br__(integer *, integer *, integer *, 
	    doublereal *, doublereal *, integer *, integer *, doublereal *, 
	    integer *, doublereal *, doublereal *, doublereal *, integer *, 
	    doublereal *, integer *, integer *, integer *, doublereal *, 
	    integer *, integer *, integer *), dlaed9_br__(integer *, integer *
	    , doublereal *, doublereal *, integer *, doublereal *, integer *, 
	    doublereal *, doublereal *, doublereal *, doublereal *, 
	    doublereal *, doublereal *, doublereal *, doublereal *, integer *)
	    ;
    integer i__, j, ds, iq, iw, iz, iq2, iwp, idel, idlm, itau;
    doublereal rhow;
    integer inear;
    extern /* Subroutine */ void dcopy_(integer *, doublereal *, integer *, 
	    doublereal *, integer *);
    integer iwsgn;
    extern /* Subroutine */ void dlamrg_(integer *, integer *, doublereal *, 
	    integer *, integer *, integer *);



/*  ===================================================================== */


    /* Parameter adjustments */
    --iwork;
    --work;
    --drec;
    --irec;
    --bhi;
    --blo;
    --indxq;
    --d__;

    /* Function Body */
    *info = 0;
    *k = 0;
    *ngiv = 0;
    *liu = 0;
    *ldu = 0;
    if (*n <= 0) {
	return 0;
    }
    if (*lirec < *n * 3 || *ldrec < *n * 7) {
	*info = -1;
	return 0;
    }

/*     Workspace: Z, DLAMBDA, W (N each), Q, Q2 (2*N each), */
/*     DELTA, WPROD, WSGN, TAU (N each), NEAR (2*N). */

    iz = 1;
    idlm = iz + *n;
    iw = idlm + *n;
    iq = iw + *n;
    iq2 = iq + (*n << 1);
    idel = iq2 + (*n << 1);
    iwp = idel + *n;
    iwsgn = iwp + *n;
    itau = iwsgn + *n;
    inear = itau + *n;

/*     z = [ last rows of left child ; first rows of right child ]. */
/*     Q(1,:) = [ first rows of left ; 0 ], Q(2,:) = [ 0 ; last rows of */
/*     right ]: the two parent boundary rows in the children's bases. */

    i__1 = *cutpnt;
    for (j = 1; j <= i__1; ++j) {
	work[iz + j - 1] = bhi[j];
	work[iq + (j - 1 << 1)] = blo[j];
	work[iq + (j - 1 << 1) + 1] = 0.;
/* L10: */
    }
    i__1 = *n;
    for (j = *cutpnt + 1; j <= i__1; ++j) {
	work[iz + j - 1] = blo[j];
	work[iq + (j - 1 << 1)] = 0.;
	work[iq + (j - 1 << 1) + 1] = bhi[j];
/* L20: */
    }

/*     Sort and deflate.  PERM -> IREC(1:N), GIVCOL -> IREC(N+1:3N), */
/*     GIVNUM -> DREC(1:2N); these are kept as the record. */

    rhow = *rho;
    dlaed8_br__(&c__2, k, n, &d__[1], &work[iq], &c__2, &indxq[1], &rhow, 
	    cutpnt, &work[iz], &work[idlm], &work[iq2], &c__2, &work[iw], &
	    irec[1], ngiv, &irec[*n + 1], &drec[1], &iwork[1], &iwork[*n + 1],
	     info);
    if (*info != 0) {
	return 0;
    }
    ds = *ngiv << 1;
    *liu = *n + (*ngiv << 1);
    *ldu = ds;

    if (*k > 0) {
	if (*k <= 2) {

/*           DLAED4/DLAED5 return the eigenvectors directly; keep the */
/*           inputs so that DLAES3 can regenerate them. */

	    dcopy_(k, &work[idlm], &c__1, &drec[ds + 1], &c__1);
	    dcopy_(k, &work[iw], &c__1, &drec[ds + *k + 1], &c__1);
	    drec[ds + (*k << 1) + 1] = rhow;
	    *ldu = ds + (*k << 1) + 1;
	}

/*        Secular roots, corrected weights and the two parent rows. */

	dlaed9_br__(k, &c__2, &d__[1], &work[iq2], &c__2, &work[iq], &c__2, &
		rhow, &work[idlm], &work[iw], &work[idel], &work[iwp], &work[
		iwsgn], &work[itau], &work[inear], info);
	if (*info != 0) {
	    return 0;
	}

	if (*k >= 3) {
	    dcopy_(k, &work[idlm], &c__1, &drec[ds + 1], &c__1);
	    dcopy_(k, &work[iw], &c__1, &drec[ds + *k + 1], &c__1);
	    dcopy_(k, &work[itau], &c__1, &drec[ds + (*k << 1) + 1], &c__1);
	    i__1 = *k << 1;
	    dcopy_(&i__1, &work[inear], &c__1, &drec[ds + *k * 3 + 1], &c__1);
	    *ldu = ds + *k * 5;
	}

	i__1 = *n - *k;
	dlamrg_(k, &i__1, &d__[1], &c__1, &c_n1, &indxq[1]);
    } else {
	i__1 = *n;
	for (i__ = 1; i__ <= i__1; ++i__) {
	    indxq[i__] = i__;
/* L30: */
	}
    }

/*     Boundary rows of the merged node (internal order). */

    i__1 = *n;
    for (j = 1; j <= i__1; ++j) {
	blo[j] = work[iq + (j - 1 << 1)];
	bhi[j] = work[iq + (j - 1 << 1) + 1];
/* L40: */
    }
    return 0;

/*     End of DLAES1 */

} /* dlaes1_ */

