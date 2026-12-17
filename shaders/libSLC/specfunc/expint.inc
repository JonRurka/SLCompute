#ifndef _SLC_SPECFUNC_EXPINT_INC_
#define _SLC_SPECFUNC_EXPINT_INC_

/* =========================================================================
 * SECTION 1 — Chebyshev evaluators
 * All series operate on t ∈ [−1,1] via the standard Clenshaw recurrence.
 * Argument mapping is done by the caller.
 * Error formula (following dawson.inc convention):
 *   err = SLC_EPSILON * Σ|d_j| + |c[0]|
 * ========================================================================= */

/* --- E1 series (used by slc_expint_E1_impl) ----------------------------- */

/* AE11: 39-term, E1(x) asymptotic for x ≤ −10, t = 20/x + 1 */
DEVICE_FUNC slc_result slc_cheb_eval_ae11(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000000017); dd=tmp; if(compute_err) e+=FABS(d); /* j=38 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000082); dd=tmp; if(compute_err) e+=FABS(d); /* j=37 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000201); dd=tmp; if(compute_err) e+=FABS(d); /* j=36 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000024); dd=tmp; if(compute_err) e+=FABS(d); /* j=35 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000000716); dd=tmp; if(compute_err) e+=FABS(d); /* j=34 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000001223); dd=tmp; if(compute_err) e+=FABS(d); /* j=33 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000862); dd=tmp; if(compute_err) e+=FABS(d); /* j=32 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000006074); dd=tmp; if(compute_err) e+=FABS(d); /* j=31 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000005561); dd=tmp; if(compute_err) e+=FABS(d); /* j=30 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000016383); dd=tmp; if(compute_err) e+=FABS(d); /* j=29 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000045571); dd=tmp; if(compute_err) e+=FABS(d); /* j=28 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000006246); dd=tmp; if(compute_err) e+=FABS(d); /* j=27 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000200327); dd=tmp; if(compute_err) e+=FABS(d); /* j=26 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000224338); dd=tmp; if(compute_err) e+=FABS(d); /* j=25 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000607990); dd=tmp; if(compute_err) e+=FABS(d); /* j=24 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000001692921); dd=tmp; if(compute_err) e+=FABS(d); /* j=23 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000960151); dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000008853444); dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000003543928); dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000040423282); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000047442060); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000179796603); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000343650105); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000868459898); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000002148771527); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000005118504888); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000012453235014); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000038711426349); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000058209273578); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000344809174450); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000056487164441); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000002804247688663); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000008113374735904); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000420236380882); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000093840434587471); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000649237843027216); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.004897651357459670); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.065088778513550150); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(0.121503239716065790);                /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(0.121503239716065790)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* AE12: 25-term, E1(x) asymptotic for −10 < x ≤ −4, t = (40/x + 7)/3 */
DEVICE_FUNC slc_result slc_cheb_eval_ae12(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000058); dd=tmp; if(compute_err) e+=FABS(d); /* j=24 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000244); dd=tmp; if(compute_err) e+=FABS(d); /* j=23 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000716); dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000537); dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000010707); dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000093709); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000492735); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000001769356); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000002905732); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000015830222); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000177476602); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000940724197); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000002844104870); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000662143777); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000066581901391); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000420650022012); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000001151381913647); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000002713395758640); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000041801320556301); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000143613366305483); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000435232492169391); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.005125843950185725); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.006764275590323141); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.158348850905782750); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(0.582417495134726740);                /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(0.582417495134726740)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* E11: 19-term, E1(x) for −4 < x ≤ −1, t = (2x + 5)/3 */
DEVICE_FUNC slc_result slc_cheb_eval_e11(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000000000108); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000000002733); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000000065457); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000001479904); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000031481541); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000627627066); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000011673686816); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000201519974874); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000003209288853329); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000046816002303176); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000620286187580820); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00007388093356262168); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00078104901449841593); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00721107776966009185); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.05692503191092901938); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.37337293866277945612); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.95540581886314195070); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 7.79407277874268027690); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-16.11346165557149402600);              /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-16.11346165557149402600)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* E12: 16-term, E1(x) for −1 < x ≤ 1 (x≠0), t = x */
DEVICE_FUNC slc_result slc_cheb_eval_e12(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000000000315); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000000010148); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000000306291); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000008635897); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000226362142); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000005485141480); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000122076581374); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000002476417211390); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000045377325690753); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000742999951611943); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00010731029253063780); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00134617078051068022); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.01441912402469889073); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.13031820798497005440); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.04272398606220957700); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.03739021479220279500);               /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.03739021479220279500)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* AE13: 25-term, E1(x) asymptotic for 1 < x ≤ 4, t = (8/x − 5)/3 */
DEVICE_FUNC slc_result slc_cheb_eval_ae13(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000000023); dd=tmp; if(compute_err) e+=FABS(d); /* j=24 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000000094); dd=tmp; if(compute_err) e+=FABS(d); /* j=23 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000000383); dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000001568); dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000006457); dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000026804); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000000112211); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000000474132); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000002023672); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000008733026); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000038145706); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000000168864333); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000000758754209); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000003466802211); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000016143270567); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000000076823455870); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000000374943193568); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000001885368984916); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000009827812880247); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.000053564132129618); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.000309118337720603); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.001926845187381145); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.013432266247902779); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.112535243483660900); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.605773246640603460);                /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.605773246640603460)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* AE14: 26-term, E1(x) asymptotic for x > 4, t = 8/x − 1 */
DEVICE_FUNC slc_result slc_cheb_eval_ae14(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000000005); dd=tmp; if(compute_err) e+=FABS(d); /* j=25 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000000016); dd=tmp; if(compute_err) e+=FABS(d); /* j=24 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000000048); dd=tmp; if(compute_err) e+=FABS(d); /* j=23 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000000148); dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000000461); dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000001463); dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000004729); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000015592); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000052538); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000181224); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000641148); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000002331588); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000008737853); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000033846628); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000135995766); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000569232420); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000002495030440); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000011526808397); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000056596491457); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000298562751447); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00001717332998937); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00010999134432661); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00080975594575573); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00722410154374659); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.08648117855259871); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.18929180007530170);                /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.18929180007530170)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* --- Shi series (used by slc_sf_Shi_r) ---------------------------------- */

/* shi_cs: 7-term, Shi(x) small-x, t = 128x²/9 − 1, |x| ≤ 0.375 */
DEVICE_FUNC slc_result slc_cheb_eval_shi(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000000000467); dd=tmp; if(compute_err) e+=FABS(d); /* j=6 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000002451817); dd=tmp; if(compute_err) e+=FABS(d); /* j=5 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000009379295591); dd=tmp; if(compute_err) e+=FABS(d); /* j=4 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000024707480372883); dd=tmp; if(compute_err) e+=FABS(d); /* j=3 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000041346787887617267); dd=tmp; if(compute_err) e+=FABS(d); /* j=2 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0039227664934234563973); dd=tmp; if(compute_err) e+=FABS(d); /* j=1 */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(0.0078372685688900950695);               /* j=0 */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(0.0078372685688900950695)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* --- fg_asymp series (used by slc_fg_asymp_f / slc_fg_asymp_g) ---------- */

/* f1_cs: 20-term, Si/Ci asymptotic f(x), t = (1/x²−0.04125)/0.02125, x ∈ [4, √50] */
DEVICE_FUNC slc_result slc_cheb_eval_f1(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000000282); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000001391); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000006935); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000035063); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000180014); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000940241); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000005007053); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000027257192); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000152176187); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000874878885); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000005206529618); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000032293492367); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000210694496288); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000001464772071460); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000011058287820557); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000093373141568271); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000927027714388562); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0011910281453357821); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0247823144996236248); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.1191081969051363610);               /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.1191081969051363610)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* f2_cs: 29-term, Si/Ci asymptotic f(x), t = 100/x²−1, x ∈ (√50, 1/√ε] */
DEVICE_FUNC slc_result slc_cheb_eval_f2(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000000432); dd=tmp; if(compute_err) e+=FABS(d); /* j=28 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000000900); dd=tmp; if(compute_err) e+=FABS(d); /* j=27 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000001901); dd=tmp; if(compute_err) e+=FABS(d); /* j=26 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000004074); dd=tmp; if(compute_err) e+=FABS(d); /* j=25 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000008868); dd=tmp; if(compute_err) e+=FABS(d); /* j=24 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000019634); dd=tmp; if(compute_err) e+=FABS(d); /* j=23 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000044259); dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000101714); dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000238654); dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000572623); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000001407606); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000003552364); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000009226360); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000024731020); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000068641396); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000198044313); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000596774674); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000001888911889); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000006324624977); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000022601970392); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000087202677705); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000368795403065); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000001745629224251); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000009526638801991); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000062693421779007); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000535066622544701); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0006752901241237738); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0166842205677959686); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.0348409253897013234);               /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.0348409253897013234)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* g1_cs: 21-term, Si/Ci asymptotic g(x), t = (1/x²−0.04125)/0.02125, x ∈ [4, √50] */
DEVICE_FUNC slc_result slc_cheb_eval_g1(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000000548); dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000002615); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000012601); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000061400); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000302892); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000001514697); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000007690431); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000039715832); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000209088918); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000001125215474); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000006210824236); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000035313205922); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000207978352949); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000001278245892595); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000008282552104503); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000057417294453025); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000435431556559844); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0003746075959202261); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0039046158173275644); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0566890984597120588); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.3040578798253495954);               /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.3040578798253495954)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* g2_cs: 34-term, Si/Ci asymptotic g(x), t = 100/x²−1, x ∈ (√50, 1/√ε] */
DEVICE_FUNC slc_result slc_cheb_eval_g2(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000000501); dd=tmp; if(compute_err) e+=FABS(d); /* j=33 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000000801); dd=tmp; if(compute_err) e+=FABS(d); /* j=32 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000001347); dd=tmp; if(compute_err) e+=FABS(d); /* j=31 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000002397); dd=tmp; if(compute_err) e+=FABS(d); /* j=30 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000004487); dd=tmp; if(compute_err) e+=FABS(d); /* j=29 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000008738); dd=tmp; if(compute_err) e+=FABS(d); /* j=28 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000017530); dd=tmp; if(compute_err) e+=FABS(d); /* j=27 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000035970); dd=tmp; if(compute_err) e+=FABS(d); /* j=26 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000075213); dd=tmp; if(compute_err) e+=FABS(d); /* j=25 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000159996); dd=tmp; if(compute_err) e+=FABS(d); /* j=24 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000346151); dd=tmp; if(compute_err) e+=FABS(d); /* j=23 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000762015); dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000001708459); dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000003905864); dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000009118621); dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000021775312); dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000053290754); dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000133950573); dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000346693311); dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000926707021); dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000002567171162); dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000007401087359); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000022318068154); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000070831906340); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000238437656302); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000859774367886); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000003364116512503); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000014534723163019); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000071056382192354); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000407444664601121); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0002899167740759160); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0028190005352706523); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0452077907957459871); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.0967329367532432218);               /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.0967329367532432218)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* --- Si/Ci series (used by slc_sf_Si_r / slc_sf_Ci_r) ------------------- */

/* si_cs: 12-term, Si(x) for |x| ≤ 4, t = (x²−8)·0.125 */
DEVICE_FUNC slc_result slc_cheb_eval_si(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000000000122); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000000016670); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000000001908387); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000000179440722); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000000013562997693); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0000000802342123706); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0000035904327241606); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0001162365390497009); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.0025631631447933978); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.0354414054866659180); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.2776578526973601892); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.1315646598184841929);               /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.1315646598184841929)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* ci_cs: 13-term, Ci(x) for 0 < x ≤ 4, t = (x²−8)·0.125 */
DEVICE_FUNC slc_result slc_cheb_eval_ci(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000000000194); dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000000028912); dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000000003622653); dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000000000376141548); dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000000031733482164); dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00000002123285954183); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00000109278524300229); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.00004157234558247209); dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.00110789252584784967); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-0.01918260436019865894); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 0.19388222659917082877); dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.03302166401177456807); dd=tmp; if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(-0.34004281856055363156);              /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(-0.34004281856055363156)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* --- expint_3 series (used by slc_sf_expint_3_r) ------------------------- */

/* expint3_cs: 24-term, Ei₃(x) for x ≤ 2, t = x³/4 − 1 */
DEVICE_FUNC slc_result slc_cheb_eval_expint3(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE(-2.0e-19);              dd=tmp; if(compute_err) e+=FABS(d); /* j=23 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.9e-18);              dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-3.36e-17);             dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 3.766e-16);            dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-4.0338e-15);           dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 4.12334e-14);          dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-4.013652e-13);         dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 3.7114816e-12);        dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-3.25195242e-11);       dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.692109538e-10);      dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-2.0990960364e-09);     dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 1.5362580199e-08);     dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.05132180807e-07);    dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 6.699240933896e-07);   dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-3.956705137384e-06);   dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.1551726264290e-05);  dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.07682239142021e-04); dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 4.90834586699330e-04); dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-2.030695581940405e-03);dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 7.599878873073774e-03);dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-2.5772733251968330e-02);dd=tmp;if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 8.0526220717231041e-02);dd=tmp;if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-2.48846446384140982e-01);dd=tmp;if(compute_err) e+=FABS(d);/* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(1.269198414221126014);                /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(1.269198414221126014)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* expint3a_cs: 23-term, Ei₃(x) asymptotic, t = 16/x³ − 1 */
DEVICE_FUNC slc_result slc_cheb_eval_expint3a(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 1.0e-19);               dd=tmp; if(compute_err) e+=FABS(d); /* j=22 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-5.0e-19);               dd=tmp; if(compute_err) e+=FABS(d); /* j=21 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.1e-18);               dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-9.4e-18);               dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 4.28e-17);              dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.991e-16);             dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 9.5531e-16);            dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-4.7331e-15);            dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.4287e-14);            dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.294906e-13);          dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 7.201041e-13);          dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-4.1957888e-12);         dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.57550158e-11);        dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.676631281e-10);       dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 1.1672234428e-09);      dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-8.7825825606e-09);      dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 7.24267589982e-08);     dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-6.671727454761e-07);    dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 7.0542392191184e-06);   dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-8.925336718327903e-05); dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 1.4503383718983009e-03);dd=tmp; if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-3.49293565204813805e-02);dd=tmp;if(compute_err) e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(1.9270464955068273729);                /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(1.9270464955068273729)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* --- atanint series (used by slc_sf_atanint_r) --------------------------- */

/* atanint_cs: 21-term, AtanInt(x), t = 2(x²−0.5) for |x|≤1 or 2(1/x²−0.5) for |x|>1 */
DEVICE_FUNC slc_result slc_cheb_eval_atanint(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp=d; d=y2*d-dd+SLC_TYPE( 7.9e-19);               dd=tmp; if(compute_err) e+=FABS(d); /* j=20 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-5.11e-18);              dd=tmp; if(compute_err) e+=FABS(d); /* j=19 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 3.301e-17);             dd=tmp; if(compute_err) e+=FABS(d); /* j=18 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-2.1460e-16);            dd=tmp; if(compute_err) e+=FABS(d); /* j=17 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 1.40387e-15);           dd=tmp; if(compute_err) e+=FABS(d); /* j=16 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-9.24929e-15);           dd=tmp; if(compute_err) e+=FABS(d); /* j=15 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 6.142987e-14);          dd=tmp; if(compute_err) e+=FABS(d); /* j=14 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-4.1174820e-13);         dd=tmp; if(compute_err) e+=FABS(d); /* j=13 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.78912620e-12);        dd=tmp; if(compute_err) e+=FABS(d); /* j=12 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-1.912678075e-11);       dd=tmp; if(compute_err) e+=FABS(d); /* j=11 */
    tmp=d; d=y2*d-dd+SLC_TYPE( 1.3307878816e-10);      dd=tmp; if(compute_err) e+=FABS(d); /* j=10 */
    tmp=d; d=y2*d-dd+SLC_TYPE(-9.4212561654e-10);      dd=tmp; if(compute_err) e+=FABS(d); /* j=9  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 6.81225282949e-09);     dd=tmp; if(compute_err) e+=FABS(d); /* j=8  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-5.057274584964e-08);    dd=tmp; if(compute_err) e+=FABS(d); /* j=7  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 3.8833853132249e-07);   dd=tmp; if(compute_err) e+=FABS(d); /* j=6  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-3.11890514107001e-06);  dd=tmp; if(compute_err) e+=FABS(d); /* j=5  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.666981285121171e-05); dd=tmp; if(compute_err) e+=FABS(d); /* j=4  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-2.5051809526248881e-04);dd=tmp; if(compute_err) e+=FABS(d); /* j=3  */
    tmp=d; d=y2*d-dd+SLC_TYPE( 2.75392550786367434e-03);dd=tmp;if(compute_err) e+=FABS(d); /* j=2  */
    tmp=d; d=y2*d-dd+SLC_TYPE(-4.176351437656746940e-02);dd=tmp;if(compute_err)e+=FABS(d); /* j=1  */
    slc_type val = x*d - dd + SLC_TYPE(0.5)*SLC_TYPE(1.91040361296235937512);               /* j=0  */
    if(compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_EPSILON)*e + FABS(SLC_TYPE(1.91040361296235937512)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* =========================================================================
 * SECTION 2 — Private implementation helpers
 * ========================================================================= */

/* -------------------------------------------------------------------------
 * slc_expint_E1_impl — core for E1 and E1_scaled
 *
 * Ports GSL expint_E1_impl (specfunc/expint.c).
 * scale=false → E1(x) = ∫ₓ∞ e^(−t)/t dt
 * scale=true  → E1_scaled(x) = eˣ·E1(x)
 *
 * Divergence from GSL:
 *   - Overflow (x < −xmax, !scale): returns NAN instead of GSL_EOVR error.
 *   - Domain (x == 0):              returns NAN instead of GSL_EDOM error.
 *   - Underflow (|result| == 0):    returns 0 silently.
 *   - Branches 2–3 (x ≤ −4): error uses FABS(s)*cr.y instead of s*cr.y;
 *     for negative x, s < 0, so GSL's s*cr.y gives a negative error term —
 *     FABS(s) keeps it non-negative while the dominant 2·ε·|val| term is
 *     the same magnitude in both cases.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_expint_E1_impl(bool compute_err, slc_type x, bool scale)
{
    slc_type xmaxt = -SLC_TYPE(SLC_LOG_MIN);
    slc_type xmax  = xmaxt - log(xmaxt);
    slc_type EPS   = SLC_TYPE(SLC_EPSILON);

    if(x < -xmax && !scale)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if(x <= SLC_TYPE(-10.0))
    {
        slc_type s  = (SLC_TYPE(1.0)/x) * (scale ? SLC_TYPE(1.0) : exp(-x));
        slc_result cr = slc_cheb_eval_ae11(compute_err, SLC_TYPE(20.0)/x + SLC_TYPE(1.0));
        slc_type val  = s * (SLC_TYPE(1.0) + cr.x);
        slc_type err  = compute_err ? FABS(s)*cr.y + SLC_TYPE(2.0)*EPS*(FABS(x)+SLC_TYPE(1.0))*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if(x <= SLC_TYPE(-4.0))
    {
        slc_type s  = (SLC_TYPE(1.0)/x) * (scale ? SLC_TYPE(1.0) : exp(-x));
        slc_result cr = slc_cheb_eval_ae12(compute_err, (SLC_TYPE(40.0)/x + SLC_TYPE(7.0)) / SLC_TYPE(3.0));
        slc_type val  = s * (SLC_TYPE(1.0) + cr.x);
        slc_type err  = compute_err ? FABS(s)*cr.y + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if(x <= SLC_TYPE(-1.0))
    {
        slc_type ln_term = -log(FABS(x));
        slc_type sf  = scale ? exp(x) : SLC_TYPE(1.0);
        slc_result cr = slc_cheb_eval_e11(compute_err, (SLC_TYPE(2.0)*x + SLC_TYPE(5.0)) / SLC_TYPE(3.0));
        slc_type val  = sf * (ln_term + cr.x);
        slc_type err  = compute_err ? sf*(cr.y + EPS*FABS(ln_term)) + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if(x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if(x <= SLC_TYPE(1.0))
    {
        slc_type ln_term = -log(FABS(x));
        slc_type sf  = scale ? exp(x) : SLC_TYPE(1.0);
        slc_result cr = slc_cheb_eval_e12(compute_err, x);
        slc_type val  = sf * (ln_term - SLC_TYPE(0.6875) + x + cr.x);
        slc_type err  = compute_err ? sf*(cr.y + EPS*FABS(ln_term)) + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if(x <= SLC_TYPE(4.0))
    {
        slc_type s  = (SLC_TYPE(1.0)/x) * (scale ? SLC_TYPE(1.0) : exp(-x));
        slc_result cr = slc_cheb_eval_ae13(compute_err, (SLC_TYPE(8.0)/x - SLC_TYPE(5.0)) / SLC_TYPE(3.0));
        slc_type val  = s * (SLC_TYPE(1.0) + cr.x);
        slc_type err  = compute_err ? s*cr.y + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if(x <= xmax || scale)
    {
        slc_type s  = (SLC_TYPE(1.0)/x) * (scale ? SLC_TYPE(1.0) : exp(-x));
        slc_result cr = slc_cheb_eval_ae14(compute_err, SLC_TYPE(8.0)/x - SLC_TYPE(1.0));
        slc_type val  = s * (SLC_TYPE(1.0) + cr.x);
        slc_type err  = compute_err ? s*(EPS + cr.y) + SLC_TYPE(2.0)*(x+SLC_TYPE(1.0))*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0)); /* underflow */
}

/* -------------------------------------------------------------------------
 * slc_expint_E2_impl — core for E2 and E2_scaled
 *
 * Ports GSL expint_E2_impl (specfunc/expint.c).
 * scale=false → E2(x) = ∫₁∞ e^(−xt)/t² dt
 * scale=true  → E2_scaled(x) = eˣ·E2(x)
 *
 * Divergence from GSL:
 *   - Overflow (x < −xmax, !scale): returns NAN instead of GSL_EOVR error.
 *   - Underflow (val == 0):         returns 0 silently.
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_expint_E2_impl(bool compute_err, slc_type x, bool scale)
{
    slc_type xmaxt = -SLC_TYPE(SLC_LOG_MIN);
    slc_type xmax  = xmaxt - log(xmaxt);
    slc_type EPS   = SLC_TYPE(SLC_EPSILON);

    if(x < -xmax && !scale)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if(x == SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(1.0), SLC_TYPE(0.0));

    if(x < SLC_TYPE(100.0))
    {
        slc_type ex    = scale ? SLC_TYPE(1.0) : exp(-x);
        slc_result cr1 = slc_expint_E1_impl(compute_err, x, scale);
        slc_type val   = ex - x * cr1.x;
        slc_type err   = compute_err ? EPS*ex + FABS(x)*cr1.y + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if(x < xmax || scale)
    {
        slc_type s    = scale ? SLC_TYPE(1.0) : exp(-x);
        slc_type y    = SLC_TYPE(1.0) / x;
        slc_type sum6 = SLC_TYPE(   5040.0) + y*(SLC_TYPE(  -40320.0) + y*(
                        SLC_TYPE( 362880.0) + y*(SLC_TYPE(-3628800.0) + y*(
                        SLC_TYPE(39916800.0) + y*(SLC_TYPE(-479001600.0) + y*(
                        SLC_TYPE(6227020800.0) + y*SLC_TYPE(-87178291200.0)))))));
        slc_type sum  = y*(SLC_TYPE(-2.0) + y*(SLC_TYPE(6.0) + y*(SLC_TYPE(-24.0) + y*(
                        SLC_TYPE(120.0) + y*(SLC_TYPE(-720.0) + y*sum6)))));
        slc_type val  = s * (SLC_TYPE(1.0) + sum) / x;
        slc_type err  = compute_err ? SLC_TYPE(2.0)*(x+SLC_TYPE(1.0))*EPS*val : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    return SLC_RESULT(SLC_TYPE(0.0), SLC_TYPE(0.0)); /* underflow */
}

/* fg_asymp — auxiliary envelope functions for Si/Ci large-x asymptotic (x ≥ 4)
 * Ports GSL fg_asymp (specfunc/sinint.c).
 * Returns f(x) = (1 + cheb)/x as .x, error as .y. */
DEVICE_FUNC slc_result slc_fg_asymp_f(bool compute_err, slc_type x)
{
    slc_type xbig = SLC_TYPE(1.0) / SLC_TYPE(SLC_SQRT_EPSILON);
    slc_type xbnd = SLC_TYPE(7.07106781187); /* sqrt(50) */
    slc_type EPS  = SLC_TYPE(SLC_EPSILON);
    slc_type x2   = x * x;

    if(x <= xbnd)
    {
        slc_result cr = slc_cheb_eval_f1(compute_err, (SLC_TYPE(1.0)/x2 - SLC_TYPE(0.04125)) / SLC_TYPE(0.02125));
        slc_type val  = (SLC_TYPE(1.0) + cr.x) / x;
        slc_type err  = compute_err ? cr.y/x + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if(x <= xbig)
    {
        slc_result cr = slc_cheb_eval_f2(compute_err, SLC_TYPE(100.0)/x2 - SLC_TYPE(1.0));
        slc_type val  = (SLC_TYPE(1.0) + cr.x) / x;
        slc_type err  = compute_err ? cr.y/x + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        /* x > 1/√ε: GSL guards against xmaxf=1/DBL_MIN overflow, omitted — 1/x cannot underflow here */
        slc_type val = SLC_TYPE(1.0) / x;
        slc_type err = compute_err ? SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

/* Returns g(x) = (1 + cheb)/x² as .x, error as .y. */
DEVICE_FUNC slc_result slc_fg_asymp_g(bool compute_err, slc_type x)
{
    slc_type xbig = SLC_TYPE(1.0) / SLC_TYPE(SLC_SQRT_EPSILON);
    slc_type xbnd = SLC_TYPE(7.07106781187); /* sqrt(50) */
    slc_type EPS  = SLC_TYPE(SLC_EPSILON);
    slc_type x2   = x * x;

    if(x <= xbnd)
    {
        slc_result cr = slc_cheb_eval_g1(compute_err, (SLC_TYPE(1.0)/x2 - SLC_TYPE(0.04125)) / SLC_TYPE(0.02125));
        slc_type val  = (SLC_TYPE(1.0) + cr.x) / x2;
        slc_type err  = compute_err ? cr.y/x2 + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if(x <= xbig)
    {
        slc_result cr = slc_cheb_eval_g2(compute_err, SLC_TYPE(100.0)/x2 - SLC_TYPE(1.0));
        slc_type val  = (SLC_TYPE(1.0) + cr.x) / x2;
        slc_type err  = compute_err ? cr.y/x2 + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        /* x > 1/√ε: GSL guards against xmaxg=1/√DBL_MIN overflow, omitted — 1/x² cannot underflow here */
        slc_type val = SLC_TYPE(1.0) / x2;
        slc_type err = compute_err ? SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

/* =========================================================================
 * SECTION 3 — Public functions
 * ========================================================================= */

/* ------------------------------------------------------------------ E1 */

DEVICE_FUNC slc_result slc_sf_expint_E1_r(bool compute_err, slc_type x)
{
    return slc_expint_E1_impl(compute_err, x, false);
}

DEVICE_FUNC slc_type slc_sf_expint_E1(slc_type x) { return slc_sf_expint_E1_r(false, x).x; }

/* ---------------------------------------------------------- E1_scaled */

DEVICE_FUNC slc_result slc_sf_expint_E1_scaled_r(bool compute_err, slc_type x)
{
    return slc_expint_E1_impl(compute_err, x, true);
}

DEVICE_FUNC slc_type slc_sf_expint_E1_scaled(slc_type x) { return slc_sf_expint_E1_scaled_r(false, x).x; }

/* ------------------------------------------------------------------ E2 */

DEVICE_FUNC slc_result slc_sf_expint_E2_r(bool compute_err, slc_type x)
{
    return slc_expint_E2_impl(compute_err, x, false);
}

DEVICE_FUNC slc_type slc_sf_expint_E2(slc_type x) { return slc_sf_expint_E2_r(false, x).x; }

/* ---------------------------------------------------------- E2_scaled */

DEVICE_FUNC slc_result slc_sf_expint_E2_scaled_r(bool compute_err, slc_type x)
{
    return slc_expint_E2_impl(compute_err, x, true);
}

DEVICE_FUNC slc_type slc_sf_expint_E2_scaled(slc_type x) { return slc_sf_expint_E2_scaled_r(false, x).x; }

/* ----------------------------------------------------------------- Ei */

DEVICE_FUNC slc_result slc_sf_expint_Ei_r(bool compute_err, slc_type x)
{
    slc_result cr = slc_expint_E1_impl(compute_err, -x, false);
    return SLC_RESULT(-cr.x, cr.y);
}

DEVICE_FUNC slc_type slc_sf_expint_Ei(slc_type x) { return slc_sf_expint_Ei_r(false, x).x; }

/* --------------------------------------------------------- Ei_scaled */

DEVICE_FUNC slc_result slc_sf_expint_Ei_scaled_r(bool compute_err, slc_type x)
{
    slc_result cr = slc_expint_E1_impl(compute_err, -x, true);
    return SLC_RESULT(-cr.x, cr.y);
}

DEVICE_FUNC slc_type slc_sf_expint_Ei_scaled(slc_type x) { return slc_sf_expint_Ei_scaled_r(false, x).x; }

/* ---------------------------------------------------------------- Shi */

DEVICE_FUNC slc_result slc_sf_Shi_r(bool compute_err, slc_type x)
{
    slc_type ax  = FABS(x);
    slc_type EPS = SLC_TYPE(SLC_EPSILON);

    if(ax < SLC_TYPE(SLC_SQRT_EPSILON))
    {
        return SLC_RESULT(x, SLC_TYPE(0.0));
    }
    else if(ax <= SLC_TYPE(0.375))
    {
        slc_result cr = slc_cheb_eval_shi(compute_err, SLC_TYPE(128.0)*x*x/SLC_TYPE(9.0) - SLC_TYPE(1.0));
        slc_type val  = x * (SLC_TYPE(1.0) + cr.x);
        slc_type err  = compute_err ? ax*cr.y + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        /* Shi(x) = 0.5*(Ei(x) + E1(x))  [GSL shint.c] */
        slc_result cr_ei = slc_sf_expint_Ei_r(compute_err, x);
        slc_result cr_e1 = slc_expint_E1_impl(compute_err, x, false);
        slc_type val = SLC_TYPE(0.5) * (cr_ei.x + cr_e1.x);
        slc_type err = compute_err ? SLC_TYPE(0.5)*(cr_ei.y + cr_e1.y) + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_Shi(slc_type x) { return slc_sf_Shi_r(false, x).x; }

/* ---------------------------------------------------------------- Chi */

DEVICE_FUNC slc_result slc_sf_Chi_r(bool compute_err, slc_type x)
{
    /* Chi(x) = 0.5*(Ei(x) - E1(x))  [GSL shint.c]
     * Divergence: domain/underflow/overflow propagate via NAN from Ei/E1 rather than error codes */
    slc_type EPS    = SLC_TYPE(SLC_EPSILON);
    slc_result cr_ei = slc_sf_expint_Ei_r(compute_err, x);
    slc_result cr_e1 = slc_expint_E1_impl(compute_err, x, false);
    slc_type val = SLC_TYPE(0.5) * (cr_ei.x - cr_e1.x);
    slc_type err = compute_err ? SLC_TYPE(0.5)*(cr_ei.y + cr_e1.y) + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

DEVICE_FUNC slc_type slc_sf_Chi(slc_type x) { return slc_sf_Chi_r(false, x).x; }

/* -------------------------------------------------------------- Ei₃(x) */

DEVICE_FUNC slc_result slc_sf_expint_3_r(bool compute_err, slc_type x)
{
    if(x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type val_inf = SLC_TYPE(0.892979511569249211);
    slc_type EPS     = SLC_TYPE(SLC_EPSILON);

    if(x < SLC_TYPE(1.6) * SLC_TYPE(SLC_ROOT3_EPSILON))
    {
        return SLC_RESULT(x, SLC_TYPE(0.0));
    }
    else if(x <= SLC_TYPE(2.0))
    {
        slc_result cr = slc_cheb_eval_expint3(compute_err, x*x*x/SLC_TYPE(4.0) - SLC_TYPE(1.0));
        slc_type val  = x * cr.x;
        slc_type err  = compute_err ? x * cr.y : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if(x < pow(-SLC_TYPE(SLC_LOG_EPSILON), SLC_TYPE(1.0/3.0)))
    {
        slc_type x3   = x * x * x;
        slc_type s    = exp(-x3) / (SLC_TYPE(3.0) * x * x);
        slc_result cr = slc_cheb_eval_expint3a(compute_err, SLC_TYPE(16.0)/x3 - SLC_TYPE(1.0));
        slc_type val  = val_inf - cr.x * s;
        slc_type err  = compute_err ? val_inf*EPS + s*cr.y : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        slc_type err = compute_err ? val_inf * EPS : SLC_TYPE(0.0);
        return SLC_RESULT(val_inf, err);
    }
}

DEVICE_FUNC slc_type slc_sf_expint_3(slc_type x) { return slc_sf_expint_3_r(false, x).x; }

/* ----------------------------------------------------------------- Si */

DEVICE_FUNC slc_result slc_sf_Si_r(bool compute_err, slc_type x)
{
    slc_type ax  = FABS(x);
    slc_type EPS = SLC_TYPE(SLC_EPSILON);

    if(ax < SLC_TYPE(SLC_SQRT_EPSILON))
    {
        return SLC_RESULT(x, SLC_TYPE(0.0));
    }
    else if(ax <= SLC_TYPE(4.0))
    {
        slc_result cr = slc_cheb_eval_si(compute_err, (x*x - SLC_TYPE(8.0)) * SLC_TYPE(0.125));
        slc_type val  = x * (SLC_TYPE(0.75) + cr.x);
        slc_type err  = compute_err ? ax*cr.y + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        slc_result f  = slc_fg_asymp_f(compute_err, ax);
        slc_result g  = slc_fg_asymp_g(compute_err, ax);
        slc_type val  = SLC_TYPE(M_PI_2) - f.x*cos(ax) - g.x*sin(ax);
        slc_type err  = compute_err ? f.y + g.y + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        if(x < SLC_TYPE(0.0)) val = -val;
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_Si(slc_type x) { return slc_sf_Si_r(false, x).x; }

/* ----------------------------------------------------------------- Ci */

DEVICE_FUNC slc_result slc_sf_Ci_r(bool compute_err, slc_type x)
{
    if(x <= SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    slc_type EPS = SLC_TYPE(SLC_EPSILON);

    if(x <= SLC_TYPE(4.0))
    {
        slc_type lx   = log(x);
        slc_result cr = slc_cheb_eval_ci(compute_err, (x*x - SLC_TYPE(8.0)) * SLC_TYPE(0.125));
        slc_type val  = lx - SLC_TYPE(0.5) + cr.x;
        slc_type err  = compute_err ? SLC_TYPE(2.0)*EPS*(FABS(lx) + SLC_TYPE(0.5)) + cr.y + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        slc_type sx   = sin(x);
        slc_type cx   = cos(x);
        slc_result f  = slc_fg_asymp_f(compute_err, x);
        slc_result g  = slc_fg_asymp_g(compute_err, x);
        slc_type val  = f.x*sx - g.x*cx;
        /* Divergence: GSL adds fabs(f.val*sin_err) + fabs(g.val*cos_err); dropped — GLSL sin/cos carry no error estimate */
        slc_type err  = compute_err ? FABS(f.y*sx) + FABS(g.y*cx) + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_Ci(slc_type x) { return slc_sf_Ci_r(false, x).x; }

/* ------------------------------------------------------------- AtanInt */

DEVICE_FUNC slc_result slc_sf_atanint_r(bool compute_err, slc_type x)
{
    slc_type ax   = FABS(x);
    slc_type EPS  = SLC_TYPE(SLC_EPSILON);
    slc_type xbig = SLC_TYPE(1.0) / SLC_TYPE(SLC_SQRT_EPSILON);

    if(ax < SLC_TYPE(0.5) * SLC_TYPE(SLC_SQRT_EPSILON))
    {
        return SLC_RESULT(x, SLC_TYPE(0.0));
    }
    else if(ax <= SLC_TYPE(1.0))
    {
        slc_result cr = slc_cheb_eval_atanint(compute_err, SLC_TYPE(2.0)*(x*x - SLC_TYPE(0.5)));
        slc_type val  = x * cr.x;
        /* Divergence: GSL uses x*cr.y which can be negative for x<0; using ax*cr.y instead */
        slc_type err  = compute_err ? ax*cr.y + EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if(ax < xbig)
    {
        slc_type sgn  = SLC_TYPE(SLC_SIGN(x));
        slc_result cr = slc_cheb_eval_atanint(compute_err, SLC_TYPE(2.0)*(SLC_TYPE(1.0)/(x*x) - SLC_TYPE(0.5)));
        slc_type val  = sgn * (SLC_TYPE(M_PI_2)*log(ax) + cr.x/ax);
        slc_type err  = compute_err ? cr.y/ax + SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else
    {
        slc_type sgn  = SLC_TYPE(SLC_SIGN(x));
        slc_type val  = sgn * (SLC_TYPE(M_PI_2)*log(ax) + SLC_TYPE(1.0)/ax);
        slc_type err  = compute_err ? SLC_TYPE(2.0)*EPS*FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
}

DEVICE_FUNC slc_type slc_sf_atanint(slc_type x) { return slc_sf_atanint_r(false, x).x; }

/* =========================================================================
 * En / En_scaled — generalised exponential integral
 * ========================================================================= */

/* -------------------------------------------------------------------------
 * slc_expint_En_impl — shared core for En and En_scaled
 *
 * GSL reference: gsl/specfunc/expint.c : expint_En_impl (static)
 *
 * Branches on (n, x, scale):
 *   n < 0              : NAN (domain error)
 *   n == 0, x == 0     : NAN (domain error)
 *   n == 0, x > 0      : scale ? 1/x : exp(-x)/x,  err = 2*eps*|val|
 *   n == 1             : slc_expint_E1_impl(compute_err, x, scale)
 *   n == 2             : slc_expint_E2_impl(compute_err, x, scale)
 *   n >= 3, x < 0      : NAN (domain error)
 *   n >= 3, x == 0     : 1/(n-1),  err = 2*eps*|val|
 *   n >= 3, x > 0      : pow(x,n-1) * slc_sf_gamma_inc_r(compute_err, 1-n, x)
 *                        scaled by exp(x) if scale=true
 *
 * Dependencies: slc_expint_E1_impl, slc_expint_E2_impl, slc_sf_gamma_inc_r,
 *               SLC_EPSILON, SLC_NAN, FABS, exp, pow,
 *               SLC_TYPE, SLC_RESULT, DEVICE_FUNC
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_expint_En_impl(bool compute_err, int n, slc_type x, bool scale)
{
    slc_type EPS = SLC_TYPE(SLC_EPSILON);

    if (n < 0)
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (n == 0) {
        if (x == SLC_TYPE(0.0))
            return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));
        slc_type val = (scale ? SLC_TYPE(1.0) : exp(-x)) / x;
        slc_type err = compute_err ? SLC_TYPE(2.0) * EPS * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    if (n == 1)
        return slc_expint_E1_impl(compute_err, x, scale);

    if (n == 2)
        return slc_expint_E2_impl(compute_err, x, scale);

    /* n >= 3 */
    if (x < SLC_TYPE(0.0))
        return SLC_RESULT(SLC_TYPE(SLC_NAN), SLC_TYPE(0.0));

    if (x == SLC_TYPE(0.0)) {
        slc_type val = SLC_TYPE(1.0) / SLC_TYPE(n - 1);
        /* Divergence: GSL multiplies by scale_factor = exp(x)=1; identical result */
        slc_type err = compute_err ? SLC_TYPE(2.0) * EPS * FABS(val) : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }

    /* En(x) = x^(n-1) * Gamma(1-n, x); scaled by exp(x) when scale=true.
     * GSL reference: gsl/specfunc/expint.c expint_En_impl, x>0 branch. */
    slc_result g   = slc_sf_gamma_inc_r(compute_err, SLC_TYPE(1 - n), x);
    slc_type pre   = pow(x, SLC_TYPE(n - 1));
    slc_type sf    = scale ? exp(x) : SLC_TYPE(1.0);
    slc_type val   = sf * pre * g.x;
    slc_type err   = compute_err
        ? SLC_TYPE(2.0) * EPS * FABS(val) + SLC_TYPE(2.0) * FABS(sf * pre * g.y)
        : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* ----------------------------------------------------------------- En */

DEVICE_FUNC slc_result slc_sf_expint_En_r(bool compute_err, int n, slc_type x)
{
    return slc_expint_En_impl(compute_err, n, x, false);
}

DEVICE_FUNC slc_type slc_sf_expint_En(int n, slc_type x) { return slc_sf_expint_En_r(false, n, x).x; }

/* --------------------------------------------------------- En_scaled */

DEVICE_FUNC slc_result slc_sf_expint_En_scaled_r(bool compute_err, int n, slc_type x)
{
    return slc_expint_En_impl(compute_err, n, x, true);
}

DEVICE_FUNC slc_type slc_sf_expint_En_scaled(int n, slc_type x) { return slc_sf_expint_En_scaled_r(false, n, x).x; }

#endif
