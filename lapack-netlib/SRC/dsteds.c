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
static integer myhuge_(integer *w) {return(HUGE_VAL);}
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

static integer c__9 = 9;
static integer c__0 = 0;
static doublereal c_b15 = 0.;
static doublereal c_b27 = 1.;
static integer c__1 = 1;
static integer c__7 = 7;
static integer c__2 = 2;
static integer c__64 = 64;

/* > \brief \b DSTEDS computes all eigenvalues and selected eigenvectors of */
/* > a symmetric tridiagonal matrix by boundary-row divide and conquer */
/* > and top-down selected-vector reconstruction. */

/*  =========== DOCUMENTATION =========== */

/* Online html documentation available at */
/*            http://www.netlib.org/lapack/explore-html/ */

/*  Definition: */
/*  =========== */

/*       SUBROUTINE DSTEDS( N, D, E, M, ISEL, Z, LDZ, WORK, LWORK, */
/*                          IWORK, LIWORK, INFO ) */

/*       INTEGER            INFO, LDZ, LIWORK, LWORK, M, N */
/*       INTEGER            ISEL( * ), IWORK( * ) */
/*       DOUBLE PRECISION   D( * ), E( * ), WORK( * ), Z( LDZ, * ) */


/* > \par Purpose: */
/*  ============= */
/* > */
/* > \verbatim */
/* > */
/* > DSTEDS computes all eigenvalues of a real symmetric tridiagonal */
/* > matrix T = X * diag(LAMBDA) * X**T and the M eigenvectors */
/* > X(:,ISEL(1:M)).  Full eigenvector matrices are formed only at the */
/* > bounded-size leaves; above them the second pass propagates blocks */
/* > with M columns.  If M=N, the requested output is itself N-by-N. */
/* > */
/* > The first pass is the values-only boundary-row divide and conquer */
/* > method of DSTEBR: every subproblem passes only its eigenvalues and */
/* > the first and last rows of its eigenvector matrix to its parent, */
/* > and every merge builds its secular eigenvectors from Lowner- */
/* > corrected weights (DLAED8_BR, DLAED9_BR).  In addition each merge is */
/* > recorded in O(n_v) numbers (DLAES1), O(N log N) in total, and the */
/* > leaf eigenvector matrices are kept. */
/* > */
/* > The second pass (DLAES2) pushes the N-by-M selection matrix from the */
/* > root of the tree to the leaves; every intermediate is at most N-by-M. */
/* > */
/* > \endverbatim */

/*  Arguments: */
/*  ========== */

/* > \param[in] N */
/* > \verbatim */
/* >          N is INTEGER */
/* >          The order of the matrix.  N >= 0. */
/* > \endverbatim */
/* > */
/* > \param[in,out] D */
/* > \verbatim */
/* >          D is DOUBLE PRECISION array, dimension (N) */
/* >          On entry, the diagonal elements of the tridiagonal matrix. */
/* >          On exit, if INFO = 0, all eigenvalues in ascending order. */
/* > \endverbatim */
/* > */
/* > \param[in,out] E */
/* > \verbatim */
/* >          E is DOUBLE PRECISION array, dimension (N-1) */
/* >          On entry, the subdiagonal elements of the tridiagonal */
/* >          matrix.  On exit, E has been destroyed. */
/* > \endverbatim */
/* > */
/* > \param[in] M */
/* > \verbatim */
/* >          M is INTEGER */
/* >          The number of wanted eigenvectors.  0 <= M <= N. */
/* > \endverbatim */
/* > */
/* > \param[in] ISEL */
/* > \verbatim */
/* >          ISEL is INTEGER array, dimension (M) */
/* >          The indices (1 = smallest eigenvalue) of the wanted */
/* >          eigenvectors, strictly increasing, 1 <= ISEL(i) <= N. */
/* > \endverbatim */
/* > */
/* > \param[out] Z */
/* > \verbatim */
/* >          Z is DOUBLE PRECISION array, dimension (LDZ, M) */
/* >          On exit, if INFO = 0, Z(:,i) is the eigenvector belonging to */
/* >          the eigenvalue D(ISEL(i)). */
/* > \endverbatim */
/* > */
/* > \param[in] LDZ */
/* > \verbatim */
/* >          LDZ is INTEGER */
/* >          The leading dimension of the array Z.  LDZ >= f2cmax(1,N). */
/* > \endverbatim */
/* > */
/* > \param[out] WORK */
/* > \verbatim */
/* >          WORK is DOUBLE PRECISION array, dimension (MAX(1,LWORK)) */
/* >          On exit, if INFO = 0, WORK(1) returns the optimal LWORK. */
/* > \endverbatim */
/* > */
/* > \param[in] LWORK */
/* > \verbatim */
/* >          LWORK is INTEGER */
/* >          The dimension of the array WORK.  With SMLSIZ = ILAENV(9, */
/* >          'DSTEDS',...), L the number of merge levels for N and */
/* >          NB = 64: */
/* >          LWORK >= N*SMLSIZ + 7*N*L + 19*N + 2*N*M + N*NB. */
/* >          For N <= 1, LWORK >= 1. */
/* >          If LWORK = -1, then a workspace query is assumed. */
/* >          A query does not reference D, E, ISEL, or Z.  If the */
/* >          required size cannot be represented by INTEGER, INFO=-9 */
/* >          is returned, also for a query. */
/* > \endverbatim */
/* > */
/* > \param[out] IWORK */
/* > \verbatim */
/* >          IWORK is INTEGER array, dimension (MAX(1,LIWORK)) */
/* >          On exit, if INFO = 0, IWORK(1) returns the optimal LIWORK. */
/* > \endverbatim */
/* > */
/* > \param[in] LIWORK */
/* > \verbatim */
/* >          LIWORK is INTEGER */
/* >          The dimension of the array IWORK. */
/* >          LIWORK >= 3*N*L + 32*N + 3 + 2*M. */
/* >          For N <= 1, LIWORK >= 1. */
/* >          If LIWORK = -1, then a workspace query is assumed. */
/* >          Workspace sizes must fit INTEGER; see LWORK above. */
/* > \endverbatim */
/* > */
/* > \param[out] INFO */
/* > \verbatim */
/* >          INFO is INTEGER */
/* >          = 0:  successful exit. */
/* >          < 0:  if INFO = -i, the i-th argument had an illegal value. */
/* >          = 1:  An eigenvalue computation failed, but its submatrix */
/* >                location cannot be encoded in INTEGER. */
/* >          > 1:  The algorithm failed to compute an eigenvalue while */
/* >                working on a submatrix lying in rows and columns */
/* >                INFO/(N+1) through MOD(INFO,N+1). */
/* > \endverbatim */

/*  Authors: */
/*  ======== */

/* > \author Univ. of Tennessee */
/* > \author Univ. of California Berkeley */
/* > \author Univ. of Colorado Denver */
/* > \author NAG Ltd. */

/* > \ingroup steds */

/* > \par Contributors: */
/*  ================== */
/* > */
/* > Ruixin Jiang and Shaoshuai Zhang, University of Electronic Science */
/* > and Technology of China */

/*  ===================================================================== */
/* Subroutine */ void dsteds_(integer *n, doublereal *d__, doublereal *e, 
	integer *m, integer *isel, doublereal *z__, integer *ldz, doublereal *
	work, integer *lwork, integer *iwork, integer *liwork, integer *info)
{
    /* System generated locals */
    integer z_dim1, z_offset, i__1, i__2;
    doublereal d__1, d__2;

    /* Local variables */
    integer b, g, i__, j, r__, n1, n2, ic, kb, ip, iv, sz, ibl, ilc, ibr, idx;
    doublereal eps;
    integer ilt, ipt, lnt, ivt, tlv, iww, iiw0, base, coef, ipan, ibnt, intb, 
	    imax, ibst, nnew, dptr, itmp, irun, iptr, nrun, tlvn;
    doublereal tiny;
    integer iboff, idrec, ldrec, iirec, lirec, ibcnt, limit, ibsiz, ibtlv, 
	    lwmin, start, ntptr;
    extern /* Subroutine */ void dlaes0_(integer *, doublereal *, doublereal *,
	     integer *, integer *, integer *, integer *, integer *, 
	    doublereal *, doublereal *, doublereal *, integer *, integer *, 
	    integer *, integer *, integer *, doublereal *, integer *, integer 
	    *), dlaes2_(integer *, integer *, integer *, integer *, 
	    doublereal *, integer *, integer *, integer *, integer *, 
	    doublereal *, integer *, doublereal *, doublereal *, doublereal *,
	     integer *, integer *);
    extern doublereal dlamch_(char *);
    extern /* Subroutine */ void dlascl_(char *, integer *, integer *, 
	    doublereal *, doublereal *, integer *, integer *, doublereal *, 
	    integer *, integer *);
    integer iblkof;
    extern /* Subroutine */ void dlamrg_(integer *, integer *, doublereal *, 
	    integer *, integer *, integer *);
    integer nblock;
    extern /* Subroutine */ void dlaset_(char *, integer *, integer *, 
	    doublereal *, doublereal *, doublereal *, integer *), 
	    xerbla_(char *, integer *, ftnlen);
    extern integer ilaenv_(integer *, char *, char *, integer *, integer *, 
	    integer *, integer *, ftnlen, ftnlen);
    integer finish;
    extern doublereal dlanst_(char *, integer *, doublereal *, doublereal *);
    integer iindxq;
    extern integer myhuge_(integer *);
    integer liwmin;
    doublereal orgnrm;
    logical lquery;
    integer smlsiz;
    extern doublereal droundup_lwork__(integer *);


/*  -- LAPACK computational routine -- */


/*  ===================================================================== */


/*     Test the input parameters. */

    /* Parameter adjustments */
    --d__;
    --e;
    --isel;
    z_dim1 = *ldz;
    z_offset = 1 + z_dim1;
    z__ -= z_offset;
    --work;
    --iwork;

    /* Function Body */
    *info = 0;
    lquery = *lwork == -1 || *liwork == -1;
    if (*n < 0) {
	*info = -1;
    } else if (*m < 0 || *m > *n) {
	*info = -4;
    } else if (*ldz < f2cmax(1,*n)) {
	*info = -7;
    }
    if (*info == 0 && ! lquery) {
	i__1 = *m;
	for (i__ = 1; i__ <= i__1; ++i__) {
	    if (isel[i__] < 1 || isel[i__] > *n) {
		*info = -5;
	    }
	    if (i__ > 1) {
		if (isel[i__] <= isel[i__ - 1]) {
		    *info = -5;
		}
	    }
/* L10: */
	}
    }

/*     Workspace. */

    if (*info == 0) {
	lwmin = 1;
	liwmin = 1;
	ldrec = 0;
	lirec = 0;
	lnt = 0;
	smlsiz = 0;
	if (*n > 1) {
	    smlsiz = ilaenv_(&c__9, "DSTEDS", " ", &c__0, &c__0, &c__0, &c__0,
		     (ftnlen)6, (ftnlen)1);
	    tlvn = 0;
	    sz = *n;
L20:
	    if (sz > smlsiz) {
		sz = sz / 2 + sz % 2;
		++tlvn;
		goto L20;
	    }

/*           Reject unrepresentable workspace sizes, including queries, */
/*           before any integer product can overflow.  After this test */
/*           the smaller record and offset expressions also fit. */

	    imax = myhuge_(&c__0);
	    limit = imax / *n;
	    coef = tlvn * 7 + 83;
	    if (smlsiz > limit) {
		*info = -9;
		goto L25;
	    }
	    if (coef > limit - smlsiz) {
		*info = -9;
		goto L25;
	    }
	    coef += smlsiz;
	    if (*m > (limit - coef) / 2) {
		*info = -9;
		goto L25;
	    }
	    lwmin = *n * (coef + (*m << 1));
	    ldrec = *n * smlsiz + *n * 7 * tlvn + (*n << 1);
	    lirec = *n * 3 * tlvn + (*n << 1);
	    lnt = *n * 14;
	    liwmin = *n * (tlvn * 3 + 32) + 3 + (*m << 1);
	}
	work[1] = droundup_lwork__(&lwmin);
	iwork[1] = liwmin;
	if (*lwork < lwmin && ! lquery) {
	    *info = -9;
	} else if (*liwork < liwmin && ! lquery) {
	    *info = -11;
	}
    }
L25:
    if (*info != 0) {
	i__1 = -(*info);
	xerbla_("DSTEDS", &i__1, (ftnlen)6);
	return;
    } else if (lquery) {
	return;
    }

    if (*n == 0) {
	return;
    }
    if (*m > 0) {
	dlaset_("A", n, m, &c_b15, &c_b15, &z__[z_offset], ldz);
    }
    if (*n == 1) {
	if (*m == 1) {
	    z__[z_dim1 + 1] = 1.;
	}
	return;
    }

/*     Real workspace layout. */

    idrec = 1;
    ibl = idrec + ldrec;
    ibr = ibl + *n;
    iww = ibr + *n;
    iv = iww + *n * 13;
    ivt = iv + *n;
    ic = ivt + *n;
    itmp = ic + *n * *m;
    ipan = itmp + *n * *m;

/*     Integer workspace layout. */

    iirec = 1;
    intb = iirec + lirec;
    iindxq = intb + lnt;
    iblkof = iindxq + *n;
    ibst = iblkof + *n;
    ibsiz = ibst + *n;
    ibtlv = ibsiz + *n;
    ibnt = ibtlv + *n;
    ibcnt = ibnt + *n;
    iboff = ibcnt + *n;
    iiw0 = iboff + *n;
    ip = iiw0 + (*n << 2) + 2;
    ipt = ip + *n;
    idx = ipt + *n;
    irun = idx + *n;
    ilt = irun + *n + 1;
    ilc = ilt + *m;

/*     Zero matrix: identity eigenvectors. */

    orgnrm = dlanst_("M", n, &d__[1], &e[1]);
    if (orgnrm == 0.) {
	i__1 = *m;
	for (i__ = 1; i__ <= i__1; ++i__) {
	    z__[isel[i__] + i__ * z_dim1] = 1.;
/* L30: */
	}
	return;
    }

/*     First pass on each unreduced block (splitting test of DSTEDC). */

    eps = dlamch_("Epsilon");
    dptr = 1;
    iptr = 1;
    ntptr = intb;
    nblock = 0;
    start = 1;
L40:
    if (start <= *n) {
	finish = start;
L50:
	if (finish < *n) {
	    tiny = eps * sqrt((d__1 = d__[finish], abs(d__1))) * sqrt((d__2 = 
		    d__[finish + 1], abs(d__2)));
	    if ((d__1 = e[finish], abs(d__1)) > tiny) {
		++finish;
		goto L50;
	    }
	}
	sz = finish - start + 1;
	++nblock;
	iwork[ibst + nblock - 1] = start;
	iwork[ibsiz + nblock - 1] = sz;
	iwork[ibnt + nblock - 1] = ntptr;
	i__1 = finish;
	for (i__ = start; i__ <= i__1; ++i__) {
	    iwork[iblkof + i__ - 1] = nblock;
/* L60: */
	}
	if (sz == 1) {
	    iwork[ibtlv + nblock - 1] = 0;
	    iwork[iindxq + start - 1] = 1;
	} else {
	    orgnrm = dlanst_("M", &sz, &d__[start], &e[start]);
	    dlascl_("G", &c__0, &c__0, &orgnrm, &c_b27, &sz, &c__1, &d__[
		    start], &sz, info);
	    i__1 = sz - 1;
	    i__2 = sz - 1;
	    dlascl_("G", &c__0, &c__0, &orgnrm, &c_b27, &i__1, &c__1, &e[
		    start], &i__2, info);
	    dlaes0_(&sz, &d__[start], &e[start], &smlsiz, &tlv, &iwork[ntptr],
		     &c__7, &iwork[iindxq + start - 1], &work[ibl], &work[ibr]
		    , &work[idrec], &ldrec, &dptr, &iwork[iirec], &lirec, &
		    iptr, &work[iww], &iwork[iiw0], info);
	    if (*info != 0) {
		if (*info > 0) {
		    if (*info == 1) {
			goto L200;
		    }
		    i__ = *info / (sz + 1) + start - 1;
		    j = *info % (sz + 1) + start - 1;
		    if (i__ > (myhuge_(&c__0) - j) / (*n + 1)) {
			*info = 1;
		    } else {
			*info = i__ * (*n + 1) + j;
		    }
		} else {
		    *info = -9;
		}
		goto L200;
	    }
	    dlascl_("G", &c__0, &c__0, &c_b27, &orgnrm, &sz, &c__1, &d__[
		    start], &sz, info);
	    iwork[ibtlv + nblock - 1] = tlv;
	    i__1 = tlv + 1;
	    ntptr += (pow_ii(&c__2, &i__1) - 1) * 7;
	}
	start = finish + 1;
	goto L40;
    }

/*     Gather eigenvalues and their root column indices. */

    i__1 = nblock;
    for (b = 1; b <= i__1; ++b) {
	start = iwork[ibst + b - 1];
	sz = iwork[ibsiz + b - 1];
	i__2 = sz;
	for (i__ = 1; i__ <= i__2; ++i__) {
	    g = start - 1 + iwork[iindxq + start + i__ - 2];
	    work[iv + start + i__ - 2] = d__[g];
	    iwork[ip + start + i__ - 2] = g;
/* L70: */
	}
/* L80: */
    }

/*     Rounding in a merge can leave a block slightly out of order. */
/*     Merge the actual nondecreasing runs, carrying the column */
/*     indices with the eigenvalues before interpreting ISEL. */

    nrun = 1;
    iwork[irun] = 1;
    i__1 = *n;
    for (i__ = 2; i__ <= i__1; ++i__) {
	if (work[iv + i__ - 1] < work[iv + i__ - 2]) {
	    ++nrun;
	    iwork[irun + nrun - 1] = i__;
	}
/* L85: */
    }
    iwork[irun + nrun] = *n + 1;
L90:
    if (nrun > 1) {
	nnew = 0;
	i__1 = nrun;
	for (r__ = 1; r__ <= i__1; r__ += 2) {
	    ++nnew;
	    iwork[irun + nnew - 1] = iwork[irun + r__ - 1];
	    if (r__ < nrun) {
		base = iwork[irun + r__ - 1];
		n1 = iwork[irun + r__] - base;
		n2 = iwork[irun + r__ + 1] - iwork[irun + r__];
		dlamrg_(&n1, &n2, &work[iv + base - 1], &c__1, &c__1, &iwork[
			idx]);
		i__2 = n1 + n2;
		for (i__ = 1; i__ <= i__2; ++i__) {
		    j = base - 1 + iwork[idx + i__ - 1];
		    work[ivt + i__ - 1] = work[iv + j - 1];
		    iwork[ipt + i__ - 1] = iwork[ip + j - 1];
/* L100: */
		}
		i__2 = n1 + n2;
		for (i__ = 1; i__ <= i__2; ++i__) {
		    work[iv + base + i__ - 2] = work[ivt + i__ - 1];
		    iwork[ip + base + i__ - 2] = iwork[ipt + i__ - 1];
/* L110: */
		}
	    }
/* L120: */
	}
	nrun = nnew;
	iwork[irun + nrun] = *n + 1;
	goto L90;
    }
    i__1 = *n;
    for (i__ = 1; i__ <= i__1; ++i__) {
	d__[i__] = work[iv + i__ - 1];
/* L130: */
    }
    if (*m == 0) {
	goto L200;
    }

/*     Distribute the wanted columns to their blocks. */

    i__1 = nblock;
    for (b = 1; b <= i__1; ++b) {
	iwork[ibcnt + b - 1] = 0;
/* L140: */
    }
    i__1 = *m;
    for (i__ = 1; i__ <= i__1; ++i__) {
	b = iwork[iblkof + iwork[ip + isel[i__] - 1] - 1];
	++iwork[ibcnt + b - 1];
/* L150: */
    }
    j = 0;
    i__1 = nblock;
    for (b = 1; b <= i__1; ++b) {
	iwork[iboff + b - 1] = j;
	j += iwork[ibcnt + b - 1];
	iwork[ibcnt + b - 1] = 0;
/* L160: */
    }
    i__1 = *m;
    for (i__ = 1; i__ <= i__1; ++i__) {
	g = iwork[ip + isel[i__] - 1];
	b = iwork[iblkof + g - 1];
	j = iwork[iboff + b - 1] + iwork[ibcnt + b - 1];
	iwork[ilt + j] = i__;
	iwork[ilc + j] = g - iwork[ibst + b - 1] + 1;
	++iwork[ibcnt + b - 1];
/* L170: */
    }

/*     Second pass on each block: reconstruct every selected column. */

    i__1 = nblock;
    for (b = 1; b <= i__1; ++b) {
	kb = iwork[ibcnt + b - 1];
	if (kb == 0) {
	    goto L180;
	}
	start = iwork[ibst + b - 1];
	sz = iwork[ibsiz + b - 1];
	j = iwork[iboff + b - 1];
	if (sz == 1) {
	    z__[start + iwork[ilt + j] * z_dim1] = 1.;
	} else {
	    tlv = iwork[ibtlv + b - 1];
	    dlaes2_(&sz, &tlv, &iwork[iwork[ibnt + b - 1]], &c__7, &work[
		    idrec], &iwork[iirec], &kb, &iwork[ilc + j], &iwork[ilt + 
		    j], &z__[start + z_dim1], ldz, &work[ic], &work[itmp], &
		    work[ipan], &c__64, info);
	    if (*info != 0) {
		j = start + sz - 1;
		if (start > (myhuge_(&c__0) - j) / (*n + 1)) {
		    *info = 1;
		} else {
		    *info = start * (*n + 1) + j;
		}
		goto L200;
	    }
	}
L180:
	;
    }

L200:
    work[1] = droundup_lwork__(&lwmin);
    iwork[1] = liwmin;
    return;

/*     End of DSTEDS */

} /* dsteds_ */

