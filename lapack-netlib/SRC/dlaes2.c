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
static integer c__1 = 1;
static integer c__0 = 0;
static doublereal c_b12 = 1.;
static doublereal c_b13 = 0.;

/* > \brief \b DLAES2 top-down reconstruction of selected eigenvectors */
/* > of one unreduced block (second pass of DSTEDS). */

/*  Definition: */
/*  =========== */

/*       SUBROUTINE DLAES2( N, TLVLS, NT, LDNT, DREC, IREC, KB, ICOL, */
/*                          OUTCOL, Z, LDZ, C, TMP, PANEL, NB, INFO ) */

/* > \par Purpose: */
/* > \verbatim */
/* > With X in root internal order and S = I(:,ICOL), evaluate */
/* > */
/* >    X*S = U * W_{L-1} * ... * W_1 * ( W_0 * S ) */
/* > */
/* > from right to left.  At a merge node v, DLAES3 overwrites its */
/* > n_v-by-KB coefficient block by W_v*C_v.  The two row blocks pass */
/* > to its children.  At a leaf p, write U_p*C_p to the output rows. */
/* > The root selection is implicit; no full intermediate eigenvector */
/* > matrix is formed unless KB=N is itself requested. */
/* > \endverbatim */

/* > \param[in] N */
/* >          Order of the unreduced block, N >= 2. */
/* > \param[in] TLVLS */
/* >          Number of merge levels, from DLAES0. */
/* > \param[in] NT */
/* >          Node table from DLAES0, dimension (LDNT,2**(TLVLS+1)-1). */
/* > \param[in] LDNT */
/* >          Leading dimension of NT, LDNT >= 7. */
/* > \param[in] DREC */
/* >          Real records from DLAES0 and DLAES1. */
/* > \param[in] IREC */
/* >          Integer records from DLAES0 and DLAES1. */
/* > \param[in] KB */
/* >          Number of selected eigenvectors of this block. */
/* > \param[in] ICOL */
/* >          Root internal indices, dimension (KB). */
/* > \param[in] OUTCOL */
/* >          Destination columns of Z, dimension (KB). */
/* > \param[out] Z */
/* >          Output rows of this block, dimension (LDZ,*). */
/* > \param[in] LDZ */
/* >          Leading dimension of Z. */
/* > \param[out] C, TMP */
/* >          Workspace, dimension (N,KB) each. */
/* > \param[out] PANEL */
/* >          Workspace, dimension (N*NB). */
/* > \param[in] NB */
/* >          Secular-basis panel width. */
/* > \param[out] INFO */
/* >          Zero on success; positive if a small secular solve failed. */
/* > */
/* > \ingroup steds */

/* > \par Contributors: */
/*  ================== */
/* > */
/* > Ruixin Jiang and Shaoshuai Zhang, University of Electronic Science */
/* > and Technology of China */

/* Subroutine */ void dlaes2_(integer *n, integer *tlvls, integer *nt, integer 
	*ldnt, doublereal *drec, integer *irec, integer *kb, integer *icol, 
	integer *outcol, doublereal *z__, integer *ldz, doublereal *c__, 
	doublereal *tmp, doublereal *panel, integer *nb, integer *info)
{
    /* System generated locals */
    integer nt_dim1, nt_offset, c_dim1, c_offset, tmp_dim1, tmp_offset, 
	    z_dim1, z_offset, i__1, i__2, i__3;

    /* Local variables */
    integer h__, i__, t, r0, np, nleaf;
    extern /* Subroutine */ void dgemm_(char *, char *, integer *, integer *, 
	    integer *, doublereal *, doublereal *, integer *, doublereal *, 
	    integer *, doublereal *, doublereal *, integer *),
	     dlaes3_(integer *, integer *, integer *, integer *, integer *, 
	    doublereal *, integer *, integer *, doublereal *, integer *, 
	    doublereal *, integer *, doublereal *, integer *, integer *);
    logical contig;


    /* Parameter adjustments */
    tmp_dim1 = *n;
    tmp_offset = 1 + tmp_dim1;
    tmp -= tmp_offset;
    c_dim1 = *n;
    c_offset = 1 + c_dim1;
    c__ -= c_offset;
    nt_dim1 = *ldnt;
    nt_offset = 1 + nt_dim1;
    nt -= nt_offset;
    --drec;
    --irec;
    --icol;
    --outcol;
    z_dim1 = *ldz;
    z_offset = 1 + z_dim1;
    z__ -= z_offset;
    --panel;

    /* Function Body */
    *info = 0;
    if (*kb <= 0) {
	return;
    }
    nleaf = pow_ii(&c__2, tlvls);

/*     A single leaf: copy selected columns of its checkpoint. */

    if (*tlvls == 0) {
	np = nt[nt_dim1 + 2];
	i__1 = *kb;
	for (t = 1; t <= i__1; ++t) {
	    i__2 = np;
	    for (i__ = 1; i__ <= i__2; ++i__) {
		z__[i__ + outcol[t] * z_dim1] = drec[nt[nt_dim1 + 7] + (icol[
			t] - 1) * np + i__ - 1];
/* L10: */
	    }
/* L20: */
	}
	return;
    }

/*     Root: generate only the columns selected by the implicit S. */

    dlaes3_(&c__1, n, &nt[nt_dim1 + 4], &nt[nt_dim1 + 5], &irec[nt[nt_dim1 + 
	    6]], &drec[nt[nt_dim1 + 7]], kb, &icol[1], &c__[c_offset], n, &
	    tmp[tmp_offset], n, &panel[1], nb, info);
    if (*info != 0) {
	return;
    }

/*     Heap order visits every parent before its children. All KB */
/*     columns are propagated at each node, with a shared row stride N. */

    i__1 = nleaf - 1;
    for (h__ = 2; h__ <= i__1; ++h__) {
	r0 = nt[h__ * nt_dim1 + 1];
	dlaes3_(&c__0, &nt[h__ * nt_dim1 + 2], &nt[h__ * nt_dim1 + 4], &nt[
		h__ * nt_dim1 + 5], &irec[nt[h__ * nt_dim1 + 6]], &drec[nt[
		h__ * nt_dim1 + 7]], kb, &icol[1], &c__[r0 + c_dim1], n, &tmp[
		tmp_offset], n, &panel[1], nb, info);
	if (*info != 0) {
	    return;
	}
/* L30: */
    }

/*     Leaves. Consecutive destinations can be written by DGEMM */
/*     directly; interleaved destinations are scattered from TMP. */

    contig = TRUE_;
    i__1 = *kb;
    for (t = 2; t <= i__1; ++t) {
	if (outcol[t] != outcol[1] + t - 1) {
	    contig = FALSE_;
	}
/* L40: */
    }
    i__1 = (nleaf << 1) - 1;
    for (h__ = nleaf; h__ <= i__1; ++h__) {
	r0 = nt[h__ * nt_dim1 + 1];
	np = nt[h__ * nt_dim1 + 2];
	if (contig) {
	    dgemm_("N", "N", &np, kb, &np, &c_b12, &drec[nt[h__ * nt_dim1 + 7]
		    ], &np, &c__[r0 + c_dim1], n, &c_b13, &z__[r0 + outcol[1] 
		    * z_dim1], ldz);
	} else {
	    dgemm_("N", "N", &np, kb, &np, &c_b12, &drec[nt[h__ * nt_dim1 + 7]
		    ], &np, &c__[r0 + c_dim1], n, &c_b13, &tmp[tmp_offset], n);
	    i__2 = *kb;
	    for (t = 1; t <= i__2; ++t) {
		i__3 = np;
		for (i__ = 1; i__ <= i__3; ++i__) {
		    z__[r0 + i__ - 1 + outcol[t] * z_dim1] = tmp[i__ + t * 
			    tmp_dim1];
/* L50: */
		}
/* L60: */
	    }
	}
/* L70: */
    }
    return;
} /* dlaes2_ */

