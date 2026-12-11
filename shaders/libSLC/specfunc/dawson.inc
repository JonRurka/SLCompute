#ifndef _SLC_SPECFUNC_DAWSON_INC_
#define _SLC_SPECFUNC_DAWSON_INC_

/* -------------------------------------------------------------------------
 * daw_cs: 16-term Chebyshev on t = 2y²−1, y ∈ [0, 1)
 * Clenshaw recurrence: y2=2x, d=dd=0, j=order downto 1: d=y2*d-dd+c[j], dd=prev_d
 * result = x*d - dd + 0.5*c[0]
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_daw(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1966204826605348760299451733333e-21); dd = tmp; if (compute_err) e += FABS(d); /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1220552135889457674416901120000e-19); dd = tmp; if (compute_err) e += FABS(d); /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.7089154168175881633584099327999e-18); dd = tmp; if (compute_err) e += FABS(d); /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3834325867246327588241074439253e-16); dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1920757131350206355421648417493e-14); dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8854942961778203370194565231369e-13); dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.3728836087920596525335493054088e-11); dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1421463577759139790347568183304e-09); dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4851982381825991798846715425114e-08); dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1462854806250163197757148949539e-06); dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.3828266270972014924994099521309e-05); dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8497327715684917456777542948066e-04); dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1549265453892985046743057753375e-02); dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2213050093908476441683979161786e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2294071479677386939899824125866e+00); dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.6351734375145949201065127736293e-02); /* j=0  */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(-0.6351734375145949201065127736293e-02)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * daw2_cs: 33-term Chebyshev on t = 0.125y²−1, y ∈ [1, 4)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_daw2(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.13261199326367178513595545891635e-19); dd = tmp; if (compute_err) e += FABS(d); /* j=32 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.10974248249996606292106299624652e-18); dd = tmp; if (compute_err) e += FABS(d); /* j=31 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.88123751354161071806469337321745e-18); dd = tmp; if (compute_err) e += FABS(d); /* j=30 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.68603684084077500979419564670102e-17); dd = tmp; if (compute_err) e += FABS(d); /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.51727953789087172679680082229329e-16); dd = tmp; if (compute_err) e += FABS(d); /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.37738863052129419795444109905930e-15); dd = tmp; if (compute_err) e += FABS(d); /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.26611733684358969193001612199626e-14); dd = tmp; if (compute_err) e += FABS(d); /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.18116907933852346973490318263084e-13); dd = tmp; if (compute_err) e += FABS(d); /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.11893100052629681879029828987302e-12); dd = tmp; if (compute_err) e += FABS(d); /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.75187305222043565872243727326771e-12); dd = tmp; if (compute_err) e += FABS(d); /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.45712216985159458151405617724103e-11); dd = tmp; if (compute_err) e += FABS(d); /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.26687999885622329284924651063339e-10); dd = tmp; if (compute_err) e += FABS(d); /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.14938503128761465059143225550110e-09); dd = tmp; if (compute_err) e += FABS(d); /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.80032409540993168075706781753561e-09); dd = tmp; if (compute_err) e += FABS(d); /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.40963490644082195241210487868917e-08); dd = tmp; if (compute_err) e += FABS(d); /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.19991403610147617829845096332198e-07); dd = tmp; if (compute_err) e += FABS(d); /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.92828292216755773260751785312273e-07); dd = tmp; if (compute_err) e += FABS(d); /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.40917551226475381271896592490038e-06); dd = tmp; if (compute_err) e += FABS(d); /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.17078578785573543710504524047844e-05); dd = tmp; if (compute_err) e += FABS(d); /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.67319286764160294344603050339520e-05); dd = tmp; if (compute_err) e += FABS(d); /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.24986849985481658331800044137276e-04); dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.87057549874170423699396581464335e-04); dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.28376573336321625302857636538295e-03); dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.86219541491065032038526983549637e-03); dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.24326740920748520596865966109343e-02); dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.63483709625962148230586094788535e-02); dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.15260781271987971743682460381640e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.33659144895270939503068230966587e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.67869305186676777092847516423676e-01); dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.12475409913779131214073498314784e+00); dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.20873845413642236789741580198858e+00); dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.31811346996168131279322878048822e+00); dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.56886544105215527114160533733674e-01); /* j=0  */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE(-0.56886544105215527114160533733674e-01)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * dawa_cs: 35-term Chebyshev on t = 32/y²−1, y ∈ [4, xbig)
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_cheb_eval_dawa(bool compute_err, slc_type x)
{
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type e = SLC_TYPE(0.0);
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.8234581460977207241098927905177e-20); dd = tmp; if (compute_err) e += FABS(d); /* j=34 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4370219827442449851134792557395e-19); dd = tmp; if (compute_err) e += FABS(d); /* j=33 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2156879197938651750392359152517e-20); dd = tmp; if (compute_err) e += FABS(d); /* j=32 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2189157877645793888894790926056e-18); dd = tmp; if (compute_err) e += FABS(d); /* j=31 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1538908873136092072837389822372e-18); dd = tmp; if (compute_err) e += FABS(d); /* j=30 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1020822731410541112977908032130e-17); dd = tmp; if (compute_err) e += FABS(d); /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1436303644349721337241628751534e-17); dd = tmp; if (compute_err) e += FABS(d); /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4681068274322495334536246507252e-17); dd = tmp; if (compute_err) e += FABS(d); /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.9987925830076495995132891200749e-17); dd = tmp; if (compute_err) e += FABS(d); /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2239559965972975375254912790237e-16); dd = tmp; if (compute_err) e += FABS(d); /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.6313439150094572347334270285250e-16); dd = tmp; if (compute_err) e += FABS(d); /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1199932056928290592803237283045e-15); dd = tmp; if (compute_err) e += FABS(d); /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3851546883566811728777594002095e-15); dd = tmp; if (compute_err) e += FABS(d); /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.7637149411014126476312362917590e-15); dd = tmp; if (compute_err) e += FABS(d); /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2282723294807358620978183957030e-14); dd = tmp; if (compute_err) e += FABS(d); /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.5788733199016569246955765071069e-14); dd = tmp; if (compute_err) e += FABS(d); /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1235856242283903407076477954739e-13); dd = tmp; if (compute_err) e += FABS(d); /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4911210272841205205940037065117e-13); dd = tmp; if (compute_err) e += FABS(d); /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4431140826646238312143429452036e-13); dd = tmp; if (compute_err) e += FABS(d); /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.4210604795440664513175461934510e-12); dd = tmp; if (compute_err) e += FABS(d); /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.2523618306809291372630886938826e-12); dd = tmp; if (compute_err) e += FABS(d); /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.3033045148075659292976266276257e-11); dd = tmp; if (compute_err) e += FABS(d); /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8563132497446451216262303166276e-11); dd = tmp; if (compute_err) e += FABS(d); /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.6260356459459576150417587283121e-11); dd = tmp; if (compute_err) e += FABS(d); /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1029414876057509247398132286413e-09); dd = tmp; if (compute_err) e += FABS(d); /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.3097780484395201125532065774268e-09); dd = tmp; if (compute_err) e += FABS(d); /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.1901336393035820112282492378024e-09); dd = tmp; if (compute_err) e += FABS(d); /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2867010501805295270343676804813e-08); dd = tmp; if (compute_err) e += FABS(d); /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2171042356577298398904312744743e-07); dd = tmp; if (compute_err) e += FABS(d); /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1358159794790727611348424505728e-06); dd = tmp; if (compute_err) e += FABS(d); /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1066453314636176955705691125906e-05); dd = tmp; if (compute_err) e += FABS(d); /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.1261182399572690001651949240377e-04); dd = tmp; if (compute_err) e += FABS(d); /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.2424864042417715453277703459889e-03); dd = tmp; if (compute_err) e += FABS(d); /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.8683252278406957990536107850768e-02); dd = tmp; if (compute_err) e += FABS(d); /* j=1  */
    slc_type val = x * d - dd + SLC_TYPE(0.5) * SLC_TYPE( 0.1690485637765703755422637438849e-01); /* j=0  */
    if (compute_err) e += FABS(val);
    slc_type err = compute_err ? SLC_TYPE(SLC_DBL_EPSILON) * e + FABS(SLC_TYPE( 0.1690485637765703755422637438849e-01)) : SLC_TYPE(0.0);
    return SLC_RESULT(val, err);
}

/* -------------------------------------------------------------------------
 * slc_sf_dawson_r -- GSL port (dawson.c : gsl_sf_dawson_e)
 *
 * Daw(x) = e^(−x²) ∫₀ˣ e^(t²) dt,  odd function, peak ≈ 0.541 at x ≈ 0.924
 *
 * Five branches on y = |x|:
 *   y < xsml  (1.225·√ε ≈ 1.83e-8)  → trivial: Daw(x) ≈ x
 *   y < 1                             → daw_cs  on t = 2y²−1,    val = x·(0.75 + C)
 *   y < 4                             → daw2_cs on t = 0.125y²−1, val = x·(0.25 + C)
 *   y < xbig  (1/(√2·√ε) ≈ 4.73e7)  → dawa_cs on t = 32/y²−1,  val = (0.5 + C)/x
 *   y < xmax  (0.1·DBL_MAX)          → asymptotic: Daw(x) ≈ 0.5/x
 *   y ≥ xmax                          → underflow → 0
 * ------------------------------------------------------------------------- */
DEVICE_FUNC slc_result slc_sf_dawson_r(bool compute_err, slc_type x)
{
    slc_type xsml = SLC_TYPE(1.225)  * SLC_TYPE(SLC_SQRT_DBL_EPSILON);
    slc_type xbig = SLC_TYPE(1.0)    / (SLC_TYPE(1.41421356237309504880) * SLC_TYPE(SLC_SQRT_DBL_EPSILON));
    slc_type xmax = SLC_TYPE(0.1)    * SLC_TYPE(SLC_DBL_MAX);

    slc_type y = FABS(x);
    slc_type val, err;

    if (y < xsml) {
        val = x;
        err = SLC_TYPE(0.0);
    } else if (y < SLC_TYPE(1.0)) {
        slc_result cr = slc_cheb_eval_daw(compute_err, SLC_TYPE(2.0)*y*y - SLC_TYPE(1.0));
        val = x * (SLC_TYPE(0.75) + cr.x);
        err = compute_err ? y * cr.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (y < SLC_TYPE(4.0)) {
        slc_result cr = slc_cheb_eval_daw2(compute_err, SLC_TYPE(0.125)*y*y - SLC_TYPE(1.0));
        val = x * (SLC_TYPE(0.25) + cr.x);
        err = compute_err ? y * cr.y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (y < xbig) {
        slc_result cr = slc_cheb_eval_dawa(compute_err, SLC_TYPE(32.0)/(y*y) - SLC_TYPE(1.0));
        val = (SLC_TYPE(0.5) + cr.x) / x;
        err = compute_err ? cr.y / y + SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else if (y < xmax) {
        val = SLC_TYPE(0.5) / x;
        err = compute_err ? SLC_TYPE(2.0) * SLC_TYPE(SLC_DBL_EPSILON) * FABS(val) : SLC_TYPE(0.0);
    } else {
        val = SLC_TYPE(0.0);
        err = SLC_TYPE(0.0);
    }

    return SLC_RESULT(val, err);
}
DEVICE_FUNC slc_type slc_sf_dawson(slc_type x) { return slc_sf_dawson_r(false, x).x; }

#endif
