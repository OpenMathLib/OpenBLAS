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
typedef struct { real r, i; } complex;
typedef struct { doublereal r, i; } doublecomplex;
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

/* I/O stuff */

typedef int flag;
typedef int ftnlen;
typedef int ftnint;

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
#define pow_zz(R,A,B) {pCd(R) = cpow(Cd(A),*(B));}
#define s_cat(lpp, rpp, rnp, np, llp) { 	ftnlen i, nc, ll; char *f__rp, *lp; 	ll = (llp); lp = (lpp); 	for(i=0; i < (int)*(np); ++i) {         	nc = ll; 	        if((rnp)[i] < nc) nc = (rnp)[i]; 	        ll -= nc;         	f__rp = (rpp)[i]; 	        while(--nc >= 0) *lp++ = *(f__rp)++;         } 	while(--ll >= 0) *lp++ = ' '; }
#define s_cmp(a,b,c,d) ((integer)strncmp((a),(b),f2cmin((c),(d))))
#define s_copy(A,B,C,D) { int __i,__m; for (__i=0, __m=f2cmin((C),(D)); __i<__m && (B)[__i] != 0; ++__i) (A)[__i] = (B)[__i]; }
#define sig_die(s, kill) { exit(1); }
#define s_stop(s, n) {exit(0);}
#define myexit_() break;
#define mycycle_() continue;
#define myceiling_(w) {ceil(w)}
//static float myhuge_(float *w) {return(HUGE_VALF);}
#define myscale(w,i) {w*2**i}
//#define mymaxloc_(w,s,e,n) {if (sizeof(*(w)) == sizeof(double)) dmaxloc_((w),*(s),*(e),n); else dmaxloc_((w),*(s),*(e),n);}
#define mymaxloc_(w,s,e,n) dmaxloc_(w,*(s),*(e),n)
static integer myhuge_(integer *w) {return(HUGE_VAL);}

static integer pow_ii(integer x, integer n) {
        integer pow; unsigned long int u;
        if (n <= 0) {
                if (n == 0 || x == 1) pow = 1;
                else if (x != -1) pow = x == 0 ? 1/x : 0;
                else n = -n;
        }
        if ((n > 0) || !(n == 0 || x == 1 || x != -1)) {
                u = n;
                for(pow = 1; ; ) {
                        if(u & 01) pow *= x;
                        if(u >>= 1) x *= x;
                        else break;
                }
        }
        return pow;
}

/* Table of constant values */

static integer c__2 = 2;
static integer c__0 = 0;

/* > \brief \b SLAES0 boundary-row divide and conquer for one unreduced */
/* > block, recording every merge (first pass of SSTEDS). */

/*  =========== DOCUMENTATION =========== */

/* Online html documentation available at */
/*            http://www.netlib.org/lapack/explore-html/ */

/*  Definition: */
/*  =========== */

/*       SUBROUTINE SLAES0( N, D, E, SMLSIZ, TLVLS, NT, LDNT, INDXQ, BLO, */
/*                          BHI, DREC, LDREC, DPTR, IREC, LIREC, IPTR, */
/*                          WORK, IWORK, INFO ) */

/*       INTEGER            DPTR, INFO, IPTR, LDNT, LDREC, LIREC, N, */
/*      $                   SMLSIZ, TLVLS */
/*       INTEGER            INDXQ( * ), IREC( * ), IWORK( * ), */
/*      $                   NT( LDNT, * ) */
/*       REAL               BHI( * ), BLO( * ), D( * ), DREC( * ), */
/*      $                   E( * ), WORK( * ) */


/* > \par Purpose: */
/*  ============= */
/* > */
/* > \verbatim */
/* > */
/* > SLAES0 computes all eigenvalues of an unreduced symmetric */
/* > tridiagonal block by the boundary-row divide and conquer method of */
/* > SSTEBR (same splitting as SLAED0_BR), and records in O(N log N) */
/* > storage what is needed to apply each merge transform later: */
/* >   leaves: the dense eigenvector matrix U_p (SSTEQR); */
/* >   merges: the record of SLAES1. */
/* > */
/* > The tree is a perfect binary tree with 2**TLVLS leaves in heap */
/* > order: node 1 is the root, 2h and 2h+1 are the children of h, the */
/* > leaves are 2**TLVLS, ..., 2**(TLVLS+1)-1 from top to bottom. */
/* > NT(:,h) describes node h: */
/* >   NT(1,h) first row (relative to the block) */
/* >   NT(2,h) size */
/* >   NT(3,h) size of the left child (0 for a leaf) */
/* >   NT(4,h) active dimension K */
/* >   NT(5,h) number of deflation rotations */
/* >   NT(6,h) start of its integer record in IREC */
/* >   NT(7,h) start of its real record in DREC (leaf: U_p) */
/* > */
/* > On exit D holds the eigenvalues in the internal order of the root */
/* > and INDXQ gives the merge order, which can have small inversions */
/* > due to rounding. Column INDXQ(i) of the root eigenvector matrix */
/* > corresponds to D(INDXQ(i)). */
/* > \endverbatim */

/*  Arguments: */
/*  ========== */

/* > \param[in] N        Order of the block, N >= 2. */
/* > \param[in,out] D    Diagonal on entry, eigenvalues on exit. */
/* > \param[in,out] E    Off-diagonal, destroyed. */
/* > \param[in] SMLSIZ   Maximum leaf size. */
/* > \param[out] TLVLS   Number of merge levels. */
/* > \param[out] NT      Node table, dimension (LDNT, 2**(TLVLS+1)-1). */
/* > \param[in] LDNT     LDNT >= 7. */
/* > \param[out] INDXQ   Sorting permutation, dimension (N). */
/* > \param[out] BLO     Workspace, dimension (N). */
/* > \param[out] BHI     Workspace, dimension (N). */
/* > \param[out] DREC    Real record storage, dimension (LDREC). */
/* > \param[in] LDREC */
/* > \param[in,out] DPTR Next free entry of DREC. */
/* > \param[out] IREC    Integer record storage, dimension (LIREC). */
/* > \param[in] LIREC */
/* > \param[in,out] IPTR Next free entry of IREC. */
/* > \param[out] WORK    Dimension (13*N). */
/* > \param[out] IWORK   Dimension (4*N+2). */
/* > \param[out] INFO    = 0: success; > 0: an eigenvalue computation */
/* >                     failed (encoded as SLAED0); 1 if the location cannot */
/* >                     be encoded in INTEGER; -1: record full. */

/* > \ingroup steds */

/* > \par Contributors: */
/*  ================== */
/* > */
/* > Ruixin Jiang and Shaoshuai Zhang, University of Electronic Science */
/* > and Technology of China */

/*  ===================================================================== */
/* Subroutine */ void slaes0_(integer *n, real *d__, real *e, integer *smlsiz, 
	integer *tlvls, integer *nt, integer *ldnt, integer *indxq, real *blo,
	 real *bhi, real *drec, integer *ldrec, integer *dptr, integer *irec, 
	integer *lirec, integer *iptr, real *work, integer *iwork, integer *
	info)
{
    /* System generated locals */
    integer nt_dim1, nt_offset, i__1, i__2, i__3;
    real r__1;

    /* Local variables */
    integer h__, i__, j, k, ldu, liu, msd2, smm1, spm1, spm2, ngiv;
    extern /* Subroutine */ void slaes1_(integer *, integer *, real *, integer 
	    *, real *, real *, real *, integer *, integer *, integer *, 
	    integer *, integer *, real *, integer *, integer *, real *, 
	    integer *, integer *);
    integer submat, curprb, subpbs;
    extern integer myhuge_(integer *);
    integer curlvl, matsiz;
    extern /* Subroutine */ void ssteqr_(char *, integer *, real *, real *, 
	    real *, integer *, real *, integer *);



/*  ===================================================================== */


    /* Parameter adjustments */
    --d__;
    --e;
    nt_dim1 = *ldnt;
    nt_offset = 1 + nt_dim1;
    nt -= nt_offset;
    --indxq;
    --blo;
    --bhi;
    --drec;
    --irec;
    --work;
    --iwork;

    /* Function Body */
    *info = 0;

/*     Partition as SLAED0 / SLAED0_BR do. */

    iwork[1] = *n;
    subpbs = 1;
    *tlvls = 0;
L10:
    if (iwork[subpbs] > *smlsiz) {
	for (j = subpbs; j >= 1; --j) {
	    iwork[j * 2] = (iwork[j] + 1) / 2;
	    iwork[(j << 1) - 1] = iwork[j] / 2;
/* L20: */
	}
	++(*tlvls);
	subpbs <<= 1;
	goto L10;
    }
    i__1 = subpbs;
    for (j = 2; j <= i__1; ++j) {
	iwork[j] += iwork[j - 1];
/* L30: */
    }

    spm1 = subpbs - 1;
    i__1 = spm1;
    for (i__ = 1; i__ <= i__1; ++i__) {
	submat = iwork[i__] + 1;
	smm1 = submat - 1;
	d__[smm1] -= (r__1 = e[smm1], abs(r__1));
	d__[submat] -= (r__1 = e[smm1], abs(r__1));
/* L40: */
    }

/*     Leaves: keep U_p and its first and last rows. */

    i__1 = spm1;
    for (i__ = 0; i__ <= i__1; ++i__) {
	if (i__ == 0) {
	    submat = 1;
	    matsiz = iwork[1];
	} else {
	    submat = iwork[i__] + 1;
	    matsiz = iwork[i__ + 1] - iwork[i__];
	}
	h__ = pow_ii(&c__2, tlvls) + i__;
	if (*dptr - 1 + matsiz * matsiz > *ldrec) {
	    *info = -1;
	    return;
	}
	ssteqr_("I", &matsiz, &d__[submat], &e[submat], &drec[*dptr], &matsiz,
		 &work[1], info);
	if (*info != 0) {
	    if (submat > (myhuge_(&c__0) - (submat + matsiz - 1)) / (*n + 1)) 
		    {
		*info = 1;
	    } else {
		*info = submat * (*n + 1) + submat + matsiz - 1;
	    }
	    return;
	}
	nt[h__ * nt_dim1 + 1] = submat;
	nt[h__ * nt_dim1 + 2] = matsiz;
	nt[h__ * nt_dim1 + 3] = 0;
	nt[h__ * nt_dim1 + 4] = matsiz;
	nt[h__ * nt_dim1 + 5] = 0;
	nt[h__ * nt_dim1 + 6] = 0;
	nt[h__ * nt_dim1 + 7] = *dptr;
	i__2 = matsiz;
	for (j = 1; j <= i__2; ++j) {
	    blo[submat + j - 1] = drec[*dptr + (j - 1) * matsiz];
	    bhi[submat + j - 1] = drec[*dptr + (j - 1) * matsiz + matsiz - 1];
	    indxq[submat + j - 1] = j;
/* L50: */
	}
	*dptr += matsiz * matsiz;
/* L60: */
    }

/*     Merge level by level, left to right (as SLAED0_BR). */

    curlvl = 1;
    curprb = 0;
L70:
    if (subpbs > 1) {
	spm2 = subpbs - 2;
	i__1 = spm2;
	for (i__ = 0; i__ <= i__1; i__ += 2) {
	    if (i__ == 0) {
		submat = 1;
		matsiz = iwork[2];
		msd2 = iwork[1];
		curprb = 0;
	    } else {
		submat = iwork[i__] + 1;
		matsiz = iwork[i__ + 2] - iwork[i__];
		msd2 = matsiz / 2;
		++curprb;
	    }
	    i__2 = *tlvls - curlvl;
	    h__ = pow_ii(&c__2, &i__2) + curprb;
	    i__2 = *lirec - *iptr + 1;
	    i__3 = *ldrec - *dptr + 1;
	    slaes1_(&matsiz, &msd2, &d__[submat], &indxq[submat], &e[submat + 
		    msd2 - 1], &blo[submat], &bhi[submat], &k, &ngiv, &irec[*
		    iptr], &i__2, &liu, &drec[*dptr], &i__3, &ldu, &work[1], &
		    iwork[(*n << 1) + 3], info);
	    if (*info != 0) {
		if (*info > 0) {
		    if (submat > (myhuge_(&c__0) - (submat + matsiz - 1)) / (*
			    n + 1)) {
			*info = 1;
		    } else {
			*info = submat * (*n + 1) + submat + matsiz - 1;
		    }
		}
		return;
	    }
	    nt[h__ * nt_dim1 + 1] = submat;
	    nt[h__ * nt_dim1 + 2] = matsiz;
	    nt[h__ * nt_dim1 + 3] = msd2;
	    nt[h__ * nt_dim1 + 4] = k;
	    nt[h__ * nt_dim1 + 5] = ngiv;
	    nt[h__ * nt_dim1 + 6] = *iptr;
	    nt[h__ * nt_dim1 + 7] = *dptr;
	    *iptr += liu;
	    *dptr += ldu;
	    iwork[i__ / 2 + 1] = iwork[i__ + 2];
/* L80: */
	}
	subpbs /= 2;
	++curlvl;
	goto L70;
    }
    return;

/*     End of SLAES0 */

} /* slaes0_ */

