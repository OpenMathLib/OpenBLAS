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

static doublereal c_b10 = 1.;
static doublereal c_b11 = 0.;

/* > \brief \b DLAES3 applies one recorded merge transform to a block of */
/* > coefficient columns (used by DSTEDS). */

/*  =========== DOCUMENTATION =========== */

/* Online html documentation available at */
/*            http://www.netlib.org/lapack/explore-html/ */

/*  Definition: */
/*  =========== */

/*       SUBROUTINE DLAES3( MODE, N, K, NGIV, IREC, DREC, NC, ICOL, C, */
/*                          LDC, TMP, LDT, PANEL, NB, INFO ) */

/*       INTEGER            INFO, K, LDC, LDT, MODE, N, NB, NC, NGIV */
/*       INTEGER            ICOL( * ), IREC( * ) */
/*       DOUBLE PRECISION   C( LDC, * ), DREC( * ), PANEL( * ), */
/*      $                   TMP( LDT, * ) */


/* > \par Purpose: */
/*  ============= */
/* > */
/* > \verbatim */
/* > */
/* > DLAES3 overwrites the N-by-NC block C by W_v * C, where W_v is the */
/* > merge transform recorded by DLAES1 (see there), without forming */
/* > W_v: */
/* >   1. TMP(1:K,:) = Y * C(1:K,:) */
/* >   2. C(PERM(j),:) = TMP(j,:) for j <= K and the old C(j,:) for j > K */
/* >      (deflated rows pass through the identity block) */
/* >   3. apply the deflation rotations in reverse order. */
/* > Steps 2 and 3 are done one column at a time, with the deflated rows */
/* > of the column staged in PANEL, so that the column stays in cache. */
/* > On exit rows 1:CUTPNT of C are coordinates in the left child basis */
/* > and the remaining rows in the right child basis. */
/* > */
/* > MODE = 0: C is dense; Y is regenerated in panels of NB columns */
/* >           (DLAES4) and applied with DGEMM. */
/* > MODE = 1: column t of C is the unit vector e_{ICOL(t)} (root); only */
/* >           the selected columns of Y are generated and written */
/* >           directly into C.  C need not be set on entry. */
/* > */
/* > \endverbatim */

/*  Arguments: */
/*  ========== */

/* > \param[in] MODE   0 (dense block) or 1 (one-hot columns). */
/* > \param[in] N      Size of the merge node. */
/* > \param[in] K      Active dimension, 0 <= K <= N. */
/* > \param[in] NGIV   Number of deflation rotations. */
/* > \param[in] IREC   Integer record of DLAES1. */
/* > \param[in] DREC   Real record of DLAES1. */
/* > \param[in] NC     Number of columns. */
/* > \param[in] ICOL   (MODE = 1) the one-hot row of each column. */
/* > \param[in,out] C  Dimension (LDC,NC). */
/* > \param[in] LDC */
/* > \param[out] TMP   Workspace, dimension (LDT,NC), LDT >= MAX(K,1). */
/* > \param[in] LDT */
/* > \param[out] PANEL Workspace, dimension (MAX(K*NB,N)). */
/* > \param[in] NB     Panel width. */
/* > \param[out] INFO  = 0: success; > 0: DLAED4 failed (K <= 2). */

/* > \ingroup steds */

/* > \par Contributors: */
/*  ================== */
/* > */
/* > Ruixin Jiang and Shaoshuai Zhang, University of Electronic Science */
/* > and Technology of China */

/*  ===================================================================== */
/* Subroutine */ void dlaes3_(integer *mode, integer *n, integer *k, integer *
	ngiv, integer *irec, doublereal *drec, integer *nc, integer *icol, 
	doublereal *c__, integer *ldc, doublereal *tmp, integer *ldt, 
	doublereal *panel, integer *nb, integer *info)
{
    /* System generated locals */
    integer c_dim1, c_offset, tmp_dim1, tmp_offset, i__1, i__2, i__3, i__4;

    /* Local variables */
    integer i__, t, ia, ib, ci, jb, jj;
    doublereal cs;
    integer ds;
    doublereal xa, xb;
    integer jw;
    doublereal sn, beta, dlam;
    extern /* Subroutine */ void dgemm_(char *, char *, integer *, integer *, 
	    integer *, doublereal *, doublereal *, integer *, doublereal *, 
	    integer *, doublereal *, doublereal *, integer *),
	     dlaed4_(integer *, integer *, doublereal *, doublereal *, 
	    doublereal *, doublereal *, doublereal *, integer *), dlaes4_(
	    integer *, integer *, doublereal *, doublereal *, doublereal *, 
	    doublereal *, doublereal *);



/*  ===================================================================== */


    /* Parameter adjustments */
    --irec;
    --drec;
    --icol;
    c_dim1 = *ldc;
    c_offset = 1 + c_dim1;
    c__ -= c_offset;
    tmp_dim1 = *ldt;
    tmp_offset = 1 + tmp_dim1;
    tmp -= tmp_offset;
    --panel;

    /* Function Body */
    *info = 0;
    if (*n <= 0 || *nc <= 0) {
	return 0;
    }
    ds = *ngiv << 1;

/*     For K <= 2 form Y explicitly in PANEL with DLAED4, exactly as */
/*     DLAED9_BR does (DLAED4/DLAED5 return normalized eigenvectors). */

    if (*k >= 1 && *k <= 2) {
	i__1 = *k;
	for (jj = 1; jj <= i__1; ++jj) {
	    dlaed4_(k, &jj, &drec[ds + 1], &drec[ds + *k + 1], &panel[(jj - 1)
		     * *k + 1], &drec[ds + (*k << 1) + 1], &dlam, info);
	    if (*info != 0) {
		return 0;
	    }
/* L10: */
	}
    }

/*     One-hot columns (root): column t of diag( Y, I ) * S is the unit */
/*     vector or one column of Y; scatter it directly into C and replay */
/*     the rotations on that column while it is in cache. */

    if (*mode == 1) {
	i__1 = *nc;
	for (t = 1; t <= i__1; ++t) {
	    i__2 = *n;
	    for (i__ = 1; i__ <= i__2; ++i__) {
		c__[i__ + t * c_dim1] = 0.;
/* L20: */
	    }
	    ci = icol[t];
	    if (ci > *k) {
		c__[irec[ci] + t * c_dim1] = 1.;
	    } else {
		if (*k <= 2) {
		    i__2 = *k;
		    for (i__ = 1; i__ <= i__2; ++i__) {
			tmp[i__ + t * tmp_dim1] = panel[(ci - 1) * *k + i__];
/* L25: */
		    }
		} else {
		    dlaes4_(k, &ci, &drec[ds + 1], &drec[ds + *k + 1], &drec[
			    ds + (*k << 1) + 1], &drec[ds + *k * 3 + 1], &tmp[
			    t * tmp_dim1 + 1]);
		}
		i__2 = *k;
		for (i__ = 1; i__ <= i__2; ++i__) {
		    c__[irec[i__] + t * c_dim1] = tmp[i__ + t * tmp_dim1];
/* L30: */
		}
	    }
	    for (i__ = *ngiv; i__ >= 1; --i__) {
		ia = irec[*n + (i__ << 1) - 1];
		ib = irec[*n + (i__ << 1)];
		cs = drec[(i__ << 1) - 1];
		sn = -drec[i__ * 2];
		xa = c__[ia + t * c_dim1];
		xb = c__[ib + t * c_dim1];
		c__[ia + t * c_dim1] = cs * xa + sn * xb;
		c__[ib + t * c_dim1] = cs * xb - sn * xa;
/* L35: */
	    }
/* L40: */
	}
	return 0;
    }

/*     Step 1: TMP(1:K,:) = Y * C(1:K,:). */

    if (*k >= 1 && *k <= 2) {
	dgemm_("N", "N", k, nc, k, &c_b10, &panel[1], k, &c__[c_offset], ldc, 
		&c_b11, &tmp[tmp_offset], ldt);
    } else if (*k >= 3) {
	i__1 = *k;
	i__2 = *nb;
	for (jb = 1; i__2 < 0 ? jb >= i__1 : jb <= i__1; jb += i__2) {
/* Computing MIN */
	    i__3 = *nb, i__4 = *k - jb + 1;
	    jw = f2cmin(i__3,i__4);
	    i__3 = jw;
	    for (jj = 1; jj <= i__3; ++jj) {
		i__4 = jb + jj - 1;
		dlaes4_(k, &i__4, &drec[ds + 1], &drec[ds + *k + 1], &drec[ds 
			+ (*k << 1) + 1], &drec[ds + *k * 3 + 1], &panel[(jj 
			- 1) * *k + 1]);
/* L50: */
	    }
	    if (jb == 1) {
		beta = 0.;
	    } else {
		beta = 1.;
	    }
	    dgemm_("N", "N", k, nc, &jw, &c_b10, &panel[1], k, &c__[jb + 
		    c_dim1], ldc, &beta, &tmp[tmp_offset], ldt);
/* L60: */
	}
    }

/*     Steps 2 and 3, one column at a time so that the column stays in */
/*     cache: copy the deflated rows (identity block), scatter all rows */
/*     back to the children's concatenated order (PERM), then replay the */
/*     deflation rotations in reverse creation order.  DLAED8_BR applied */
/*     DROT( Q(:,a), Q(:,b), c, s ) to the columns of the children's */
/*     basis; on coordinates this is a rotation with (c, -s). */

    i__2 = *nc;
    for (t = 1; t <= i__2; ++t) {

/*        PANEL(1:N) is free after the products above and is small */
/*        enough to stay in cache: take a copy of the column there so */
/*        that the scatter reads the deflated rows from cache instead of */
/*        going through the N-by-NC array TMP. */

	i__1 = *n;
	for (i__ = *k + 1; i__ <= i__1; ++i__) {
	    panel[i__] = c__[i__ + t * c_dim1];
/* L65: */
	}
	i__1 = *k;
	for (i__ = 1; i__ <= i__1; ++i__) {
	    c__[irec[i__] + t * c_dim1] = tmp[i__ + t * tmp_dim1];
/* L70: */
	}
	i__1 = *n;
	for (i__ = *k + 1; i__ <= i__1; ++i__) {
	    c__[irec[i__] + t * c_dim1] = panel[i__];
/* L75: */
	}
	for (i__ = *ngiv; i__ >= 1; --i__) {
	    ia = irec[*n + (i__ << 1) - 1];
	    ib = irec[*n + (i__ << 1)];
	    cs = drec[(i__ << 1) - 1];
	    sn = -drec[i__ * 2];
	    xa = c__[ia + t * c_dim1];
	    xb = c__[ib + t * c_dim1];
	    c__[ia + t * c_dim1] = cs * xa + sn * xb;
	    c__[ib + t * c_dim1] = cs * xb - sn * xa;
/* L80: */
	}
/* L90: */
    }
    return 0;

/*     End of DLAES3 */

} /* dlaes3_ */

