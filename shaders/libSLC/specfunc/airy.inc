#ifndef _SLC_SPECFUNC_AIRY_INC_
#define _SLC_SPECFUNC_AIRY_INC_

#ifndef SLC_SF_AIRY_USE_GPU_IMPL
#define SLC_SF_AIRY_USE_GPU_IMPL false
#endif

/* Clenshaw recurrence for a Chebyshev series on [-1,1].
 * coeff: local const slc_type array; n: number of coefficients (order+1); x: argument in [-1,1].
 * Writes the evaluated value into result_val and a truncation error bound into result_err. */
#define SLC_CHEB_EVAL(result_val, result_err, coeff, n, x)                      \
    do{                                                                            \
        slc_type _d = SLC_TYPE(0.0), _dd = SLC_TYPE(0.0);                       \
        slc_type _y2 = SLC_TYPE(2.0) * (x);                                     \
        for (int _j = (n) - 1; _j >= 1; _j--) {                                 \
            slc_type _tmp = _d;                                                  \
            _d  = _y2 * _d - _dd + (coeff)[_j];                                 \
            _dd = _tmp;                                                          \
        }                                                                        \
        (result_val) = (x) * _d - _dd + SLC_TYPE(0.5) * (coeff)[0];             \
        (result_err) = SLC_TYPE(SLC_DBL_EPSILON) * FABS(result_val)              \
                     + FABS((coeff)[(n) - 1]);                                   \
    }while(false)

/* Airy modulus M(x) for x < -1, defined by Ai(x) = M(x)·cos(θ(x)).
 * Returns slc_result(M_val, M_err). Uses Chebyshev tables am21/am22. */
DEVICE_FUNC slc_result slc_airy_modulus(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_type m_val, m_err;
    if (x < SLC_TYPE(-2.0)) {
        const slc_type z = SLC_TYPE(16.0) / (x*x*x) + SLC_TYPE(1.0);
        const slc_type am21[37] = slc_type[37](
            SLC_TYPE(0.0065809191761485),
            SLC_TYPE(0.0023675984685722),
            SLC_TYPE(0.0001324741670371),
            SLC_TYPE(0.0000157600904043),
            SLC_TYPE(0.0000027529702663),
            SLC_TYPE(0.0000006102679017),
            SLC_TYPE(0.0000001595088468),
            SLC_TYPE(0.0000000471033947),
            SLC_TYPE(0.0000000152933871),
            SLC_TYPE(0.0000000053590722),
            SLC_TYPE(0.0000000020000910),
            SLC_TYPE(0.0000000007872292),
            SLC_TYPE(0.0000000003243103),
            SLC_TYPE(0.0000000001390106),
            SLC_TYPE(0.0000000000617011),
            SLC_TYPE(0.0000000000282491),
            SLC_TYPE(0.0000000000132979),
            SLC_TYPE(0.0000000000064188),
            SLC_TYPE(0.0000000000031697),
            SLC_TYPE(0.0000000000015981),
            SLC_TYPE(0.0000000000008213),
            SLC_TYPE(0.0000000000004296),
            SLC_TYPE(0.0000000000002284),
            SLC_TYPE(0.0000000000001232),
            SLC_TYPE(0.0000000000000675),
            SLC_TYPE(0.0000000000000374),
            SLC_TYPE(0.0000000000000210),
            SLC_TYPE(0.0000000000000119),
            SLC_TYPE(0.0000000000000068),
            SLC_TYPE(0.0000000000000039),
            SLC_TYPE(0.0000000000000023),
            SLC_TYPE(0.0000000000000013),
            SLC_TYPE(0.0000000000000008),
            SLC_TYPE(0.0000000000000005),
            SLC_TYPE(0.0000000000000003),
            SLC_TYPE(0.0000000000000001),
            SLC_TYPE(0.0000000000000001)
        );
        SLC_CHEB_EVAL(m_val, m_err, am21, 37, z);
    } else {
        const slc_type z = (SLC_TYPE(16.0) / (x*x*x) + SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type am22[33] = slc_type[33](
            SLC_TYPE(-0.01562844480625341),
            SLC_TYPE( 0.00778336445239681),
            SLC_TYPE( 0.00086705777047718),
            SLC_TYPE( 0.00015696627315611),
            SLC_TYPE( 0.00003563962571432),
            SLC_TYPE( 0.00000924598335425),
            SLC_TYPE( 0.00000262110161850),
            SLC_TYPE( 0.00000079188221651),
            SLC_TYPE( 0.00000025104152792),
            SLC_TYPE( 0.00000008265223206),
            SLC_TYPE( 0.00000002805711662),
            SLC_TYPE( 0.00000000976821090),
            SLC_TYPE( 0.00000000347407923),
            SLC_TYPE( 0.00000000125828132),
            SLC_TYPE( 0.00000000046298826),
            SLC_TYPE( 0.00000000017272825),
            SLC_TYPE( 0.00000000006523192),
            SLC_TYPE( 0.00000000002490471),
            SLC_TYPE( 0.00000000000960156),
            SLC_TYPE( 0.00000000000373448),
            SLC_TYPE( 0.00000000000146417),
            SLC_TYPE( 0.00000000000057826),
            SLC_TYPE( 0.00000000000022991),
            SLC_TYPE( 0.00000000000009197),
            SLC_TYPE( 0.00000000000003700),
            SLC_TYPE( 0.00000000000001496),
            SLC_TYPE( 0.00000000000000608),
            SLC_TYPE( 0.00000000000000248),
            SLC_TYPE( 0.00000000000000101),
            SLC_TYPE( 0.00000000000000041),
            SLC_TYPE( 0.00000000000000017),
            SLC_TYPE( 0.00000000000000007),
            SLC_TYPE( 0.00000000000000002)
        );
        SLC_CHEB_EVAL(m_val, m_err, am22, 33, z);
    }
    const slc_type m   = SLC_TYPE(0.3125) + m_val;
    const slc_type sqx = sqrt(-x);
    const slc_type val = sqrt(m / sqx);
    const slc_type rel = (FABS(m_val) > SLC_TYPE(0.0)) ? FABS(m_err / m_val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, FABS(val) * (eps_mach + rel));
}

/* Airy phase θ(x) for x < -1, defined by Ai(x) = M(x)·cos(θ(x)).
 * Returns slc_result(θ_val, θ_err). Uses Chebyshev tables ath1/ath2. */
DEVICE_FUNC slc_result slc_airy_phase(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_type p_val, p_err;
    if (x < SLC_TYPE(-2.0)) {
        const slc_type z = SLC_TYPE(16.0) / (x*x*x) + SLC_TYPE(1.0);
        const slc_type ath1[36] = slc_type[36](
            SLC_TYPE(-0.07125837815669365),
            SLC_TYPE(-0.00590471979831451),
            SLC_TYPE(-0.00012114544069499),
            SLC_TYPE(-0.00000988608542270),
            SLC_TYPE(-0.00000138084097352),
            SLC_TYPE(-0.00000026142640172),
            SLC_TYPE(-0.00000006050432589),
            SLC_TYPE(-0.00000001618436223),
            SLC_TYPE(-0.00000000483464911),
            SLC_TYPE(-0.00000000157655272),
            SLC_TYPE(-0.00000000055231518),
            SLC_TYPE(-0.00000000020545441),
            SLC_TYPE(-0.00000000008043412),
            SLC_TYPE(-0.00000000003291252),
            SLC_TYPE(-0.00000000001399875),
            SLC_TYPE(-0.00000000000616151),
            SLC_TYPE(-0.00000000000279614),
            SLC_TYPE(-0.00000000000130428),
            SLC_TYPE(-0.00000000000062373),
            SLC_TYPE(-0.00000000000030512),
            SLC_TYPE(-0.00000000000015239),
            SLC_TYPE(-0.00000000000007758),
            SLC_TYPE(-0.00000000000004020),
            SLC_TYPE(-0.00000000000002117),
            SLC_TYPE(-0.00000000000001132),
            SLC_TYPE(-0.00000000000000614),
            SLC_TYPE(-0.00000000000000337),
            SLC_TYPE(-0.00000000000000188),
            SLC_TYPE(-0.00000000000000105),
            SLC_TYPE(-0.00000000000000060),
            SLC_TYPE(-0.00000000000000034),
            SLC_TYPE(-0.00000000000000020),
            SLC_TYPE(-0.00000000000000011),
            SLC_TYPE(-0.00000000000000007),
            SLC_TYPE(-0.00000000000000004),
            SLC_TYPE(-0.00000000000000002)
        );
        SLC_CHEB_EVAL(p_val, p_err, ath1, 36, z);
    } else {
        const slc_type z = (SLC_TYPE(16.0) / (x*x*x) + SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type ath2[32] = slc_type[32](
            SLC_TYPE( 0.00440527345871877),
            SLC_TYPE(-0.03042919452318455),
            SLC_TYPE(-0.00138565328377179),
            SLC_TYPE(-0.00018044439089549),
            SLC_TYPE(-0.00003380847108327),
            SLC_TYPE(-0.00000767818353522),
            SLC_TYPE(-0.00000196783944371),
            SLC_TYPE(-0.00000054837271158),
            SLC_TYPE(-0.00000016254615505),
            SLC_TYPE(-0.00000005053049981),
            SLC_TYPE(-0.00000001631580701),
            SLC_TYPE(-0.00000000543420411),
            SLC_TYPE(-0.00000000185739855),
            SLC_TYPE(-0.00000000064895120),
            SLC_TYPE(-0.00000000023105948),
            SLC_TYPE(-0.00000000008363282),
            SLC_TYPE(-0.00000000003071196),
            SLC_TYPE(-0.00000000001142367),
            SLC_TYPE(-0.00000000000429811),
            SLC_TYPE(-0.00000000000163389),
            SLC_TYPE(-0.00000000000062693),
            SLC_TYPE(-0.00000000000024260),
            SLC_TYPE(-0.00000000000009461),
            SLC_TYPE(-0.00000000000003716),
            SLC_TYPE(-0.00000000000001469),
            SLC_TYPE(-0.00000000000000584),
            SLC_TYPE(-0.00000000000000233),
            SLC_TYPE(-0.00000000000000093),
            SLC_TYPE(-0.00000000000000037),
            SLC_TYPE(-0.00000000000000015),
            SLC_TYPE(-0.00000000000000006),
            SLC_TYPE(-0.00000000000000002)
        );
        SLC_CHEB_EVAL(p_val, p_err, ath2, 32, z);
    }
    const slc_type p   = SLC_TYPE(-0.625) + p_val;
    const slc_type sqx = sqrt(-x);
    const slc_type val = SLC_TYPE(M_PI*0.25) - x * sqx * p;
    const slc_type rel = (FABS(p_val) > SLC_TYPE(0.0)) ? FABS(p_err / p_val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, FABS(val) * (eps_mach + rel));
}

/* Scaled Ai evaluator for x >= 1: Ai_scaled(x) = Ai(x)·exp(2x^(3/2)/3).
 * Returns slc_result(val, err). Uses Chebyshev table aip. */
DEVICE_FUNC slc_result slc_airy_aie(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    const slc_type sqx = sqrt(x);
    const slc_type z   = SLC_TYPE(2.0) / (x * sqx) - SLC_TYPE(1.0);
    const slc_type y   = sqrt(sqx);  /* x^(1/4) */
    const slc_type aip[36] = slc_type[36](
        SLC_TYPE(-0.0187519297793867540198),
        SLC_TYPE(-0.0091443848250055004725),
        SLC_TYPE( 0.0009010457337825074652),
        SLC_TYPE(-0.0001394184127221491507),
        SLC_TYPE( 0.0000273815815785209370),
        SLC_TYPE(-0.0000062750421119959424),
        SLC_TYPE( 0.0000016064844184831521),
        SLC_TYPE(-0.0000004476392158510354),
        SLC_TYPE( 0.0000001334635874651668),
        SLC_TYPE(-0.0000000420735334263215),
        SLC_TYPE( 0.0000000139021990246364),
        SLC_TYPE(-0.0000000047831848068048),
        SLC_TYPE( 0.0000000017047897907465),
        SLC_TYPE(-0.0000000006268389576018),
        SLC_TYPE( 0.0000000002369824276612),
        SLC_TYPE(-0.0000000000918641139267),
        SLC_TYPE( 0.0000000000364278543037),
        SLC_TYPE(-0.0000000000147475551725),
        SLC_TYPE( 0.0000000000060851006556),
        SLC_TYPE(-0.0000000000025552772234),
        SLC_TYPE( 0.0000000000010906187250),
        SLC_TYPE(-0.0000000000004725870319),
        SLC_TYPE( 0.0000000000002076969064),
        SLC_TYPE(-0.0000000000000924976214),
        SLC_TYPE( 0.0000000000000417096723),
        SLC_TYPE(-0.0000000000000190299093),
        SLC_TYPE( 0.0000000000000087790676),
        SLC_TYPE(-0.0000000000000040927557),
        SLC_TYPE( 0.0000000000000019271068),
        SLC_TYPE(-0.0000000000000009160199),
        SLC_TYPE( 0.0000000000000004393567),
        SLC_TYPE(-0.0000000000000002125503),
        SLC_TYPE( 0.0000000000000001036735),
        SLC_TYPE(-0.0000000000000000509642),
        SLC_TYPE( 0.0000000000000000252377),
        SLC_TYPE(-0.0000000000000000125793)
    );
    slc_type c_val, c_err;
    SLC_CHEB_EVAL(c_val, c_err, aip, 36, z);
    const slc_type val = (SLC_TYPE(0.28125) + c_val) / y;
    return SLC_RESULT(val, c_err / y + eps_mach * FABS(val));
}

/* Scaled Bi evaluator for x >= 2: Bi_scaled(x) = Bi(x)·exp(-2x^(3/2)/3).
 * Returns slc_result(val, err). Uses Chebyshev tables bip (2<=x<4) and bip2 (x>=4). */
DEVICE_FUNC slc_result slc_airy_bie(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    const slc_type sqx = sqrt(x);
    const slc_type y   = sqrt(sqx);  /* x^(1/4) */
    slc_type c_val, c_err;
    if (x < SLC_TYPE(4.0)) {
        const slc_type ATR = SLC_TYPE(8.7506905708484345);
        const slc_type BTR = SLC_TYPE(-2.0938363213560543);
        const slc_type z   = ATR / (x * sqx) + BTR;
        const slc_type bip[24] = slc_type[24](
            SLC_TYPE(-0.08322047477943447),
            SLC_TYPE( 0.01146118927371174),
            SLC_TYPE( 0.00042896440718911),
            SLC_TYPE(-0.00014906639379950),
            SLC_TYPE(-0.00001307659726787),
            SLC_TYPE( 0.00000632759839610),
            SLC_TYPE(-0.00000042226696982),
            SLC_TYPE(-0.00000019147186298),
            SLC_TYPE( 0.00000006453106284),
            SLC_TYPE(-0.00000000784485467),
            SLC_TYPE(-0.00000000096077216),
            SLC_TYPE( 0.00000000070004713),
            SLC_TYPE(-0.00000000017731789),
            SLC_TYPE( 0.00000000002272089),
            SLC_TYPE( 0.00000000000165404),
            SLC_TYPE(-0.00000000000185171),
            SLC_TYPE( 0.00000000000059576),
            SLC_TYPE(-0.00000000000012194),
            SLC_TYPE( 0.00000000000001334),
            SLC_TYPE( 0.00000000000000172),
            SLC_TYPE(-0.00000000000000145),
            SLC_TYPE( 0.00000000000000049),
            SLC_TYPE(-0.00000000000000011),
            SLC_TYPE( 0.00000000000000001)
        );
        SLC_CHEB_EVAL(c_val, c_err, bip, 24, z);
    } else {
        const slc_type z = SLC_TYPE(16.0) / (x * sqx) - SLC_TYPE(1.0);
        const slc_type bip2[29] = slc_type[29](
            SLC_TYPE(-0.113596737585988679),
            SLC_TYPE( 0.0041381473947881595),
            SLC_TYPE( 0.0001353470622119332),
            SLC_TYPE( 0.0000104273166530153),
            SLC_TYPE( 0.0000013474954767849),
            SLC_TYPE( 0.0000001696537405438),
            SLC_TYPE(-0.0000000100965008656),
            SLC_TYPE(-0.0000000167291194937),
            SLC_TYPE(-0.0000000045815364485),
            SLC_TYPE( 0.0000000003736681366),
            SLC_TYPE( 0.0000000005766930320),
            SLC_TYPE( 0.0000000000621812650),
            SLC_TYPE(-0.0000000000632941202),
            SLC_TYPE(-0.0000000000149150479),
            SLC_TYPE( 0.0000000000078896213),
            SLC_TYPE( 0.0000000000024960513),
            SLC_TYPE(-0.0000000000012130075),
            SLC_TYPE(-0.0000000000003740493),
            SLC_TYPE( 0.0000000000002237727),
            SLC_TYPE( 0.0000000000000474902),
            SLC_TYPE(-0.0000000000000452616),
            SLC_TYPE(-0.0000000000000030172),
            SLC_TYPE( 0.0000000000000091058),
            SLC_TYPE(-0.0000000000000009814),
            SLC_TYPE(-0.0000000000000016429),
            SLC_TYPE( 0.0000000000000005533),
            SLC_TYPE( 0.0000000000000002175),
            SLC_TYPE(-0.0000000000000001737),
            SLC_TYPE(-0.0000000000000000010)
        );
        SLC_CHEB_EVAL(c_val, c_err, bip2, 29, z);
    }
    const slc_type val = (SLC_TYPE(0.625) + c_val) / y;
    return SLC_RESULT(val, c_err / y + eps_mach * FABS(val));
}

/* Derivative modulus N(x) for x <= -1, defined by Ai'(x) = N(x)·cos(φ(x)).
 * Three regions: x<=-4 (an20, z=128/x³+1), -4<x<=-2 (an21, z=(128/x³+9)/7),
 *               -2<x<=-1 (an22, z=(16/x³+9)/7). val = sqrt((0.3125+cheb)·√(-x)). */
DEVICE_FUNC slc_result slc_airy_deriv_modulus(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_type a_val, a_err;
    if (x <= SLC_TYPE(-4.0)) {
        const slc_type z = SLC_TYPE(128.0) / (x*x*x) + SLC_TYPE(1.0);
        const slc_type an20[16] = slc_type[16](
            SLC_TYPE( 0.0126732217145738027),
            SLC_TYPE(-0.0005212847072615621),
            SLC_TYPE(-0.0000052672111140370),
            SLC_TYPE(-0.0000001628202185026),
            SLC_TYPE(-0.0000000090991442687),
            SLC_TYPE(-0.0000000007438647126),
            SLC_TYPE(-0.0000000000795494752),
            SLC_TYPE(-0.0000000000104050944),
            SLC_TYPE(-0.0000000000015932426),
            SLC_TYPE(-0.0000000000002770648),
            SLC_TYPE(-0.0000000000000535343),
            SLC_TYPE(-0.0000000000000113062),
            SLC_TYPE(-0.0000000000000025772),
            SLC_TYPE(-0.0000000000000006278),
            SLC_TYPE(-0.0000000000000001621),
            SLC_TYPE(-0.0000000000000000441)
        );
        SLC_CHEB_EVAL(a_val, a_err, an20, 16, z);
    } else if (x <= SLC_TYPE(-2.0)) {
        const slc_type z = (SLC_TYPE(128.0) / (x*x*x) + SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type an21[24] = slc_type[24](
            SLC_TYPE( 0.0198313155263169394),
            SLC_TYPE(-0.0029376249067087533),
            SLC_TYPE(-0.0001136260695958196),
            SLC_TYPE(-0.0000100554451087156),
            SLC_TYPE(-0.0000013048787116563),
            SLC_TYPE(-0.0000002123881993151),
            SLC_TYPE(-0.0000000402270833384),
            SLC_TYPE(-0.0000000084996745953),
            SLC_TYPE(-0.0000000019514839426),
            SLC_TYPE(-0.0000000004783865344),
            SLC_TYPE(-0.0000000001236733992),
            SLC_TYPE(-0.0000000000334137486),
            SLC_TYPE(-0.0000000000093702824),
            SLC_TYPE(-0.0000000000027130128),
            SLC_TYPE(-0.0000000000008075954),
            SLC_TYPE(-0.0000000000002463214),
            SLC_TYPE(-0.0000000000000767656),
            SLC_TYPE(-0.0000000000000243883),
            SLC_TYPE(-0.0000000000000078831),
            SLC_TYPE(-0.0000000000000025882),
            SLC_TYPE(-0.0000000000000008619),
            SLC_TYPE(-0.0000000000000002908),
            SLC_TYPE(-0.0000000000000000993),
            SLC_TYPE(-0.0000000000000000343)
        );
        SLC_CHEB_EVAL(a_val, a_err, an21, 24, z);
    } else {
        const slc_type z = (SLC_TYPE(16.0) / (x*x*x) + SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type an22[33] = slc_type[33](
            SLC_TYPE( 0.0537418629629794329),
            SLC_TYPE(-0.0126661435859883193),
            SLC_TYPE(-0.0011924334106593007),
            SLC_TYPE(-0.0002032327627275655),
            SLC_TYPE(-0.0000446468963075164),
            SLC_TYPE(-0.0000113359036053123),
            SLC_TYPE(-0.0000031641352378546),
            SLC_TYPE(-0.0000009446708886149),
            SLC_TYPE(-0.0000002966562236472),
            SLC_TYPE(-0.0000000969118892024),
            SLC_TYPE(-0.0000000326822538653),
            SLC_TYPE(-0.0000000113144618964),
            SLC_TYPE(-0.0000000040042691002),
            SLC_TYPE(-0.0000000014440333684),
            SLC_TYPE(-0.0000000005292853746),
            SLC_TYPE(-0.0000000001967763374),
            SLC_TYPE(-0.0000000000740800096),
            SLC_TYPE(-0.0000000000282016314),
            SLC_TYPE(-0.0000000000108440066),
            SLC_TYPE(-0.0000000000042074801),
            SLC_TYPE(-0.0000000000016459150),
            SLC_TYPE(-0.0000000000006486827),
            SLC_TYPE(-0.0000000000002574095),
            SLC_TYPE(-0.0000000000001027889),
            SLC_TYPE(-0.0000000000000412846),
            SLC_TYPE(-0.0000000000000166711),
            SLC_TYPE(-0.0000000000000067657),
            SLC_TYPE(-0.0000000000000027585),
            SLC_TYPE(-0.0000000000000011296),
            SLC_TYPE(-0.0000000000000004645),
            SLC_TYPE(-0.0000000000000001917),
            SLC_TYPE(-0.0000000000000000794),
            SLC_TYPE(-0.0000000000000000330)
        );
        SLC_CHEB_EVAL(a_val, a_err, an22, 33, z);
    }
    const slc_type a   = SLC_TYPE(0.3125) + a_val;
    const slc_type sqx = sqrt(-x);
    const slc_type val = sqrt(a * sqx);  /* N = sqrt((0.3125+cheb)·√(-x)), cf. M = sqrt((0.3125+cheb)/√(-x)) */
    const slc_type rel = (FABS(a_val) > SLC_TYPE(0.0)) ? FABS(a_err / a_val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, FABS(val) * (eps_mach + rel));
}

/* Derivative phase φ(x) for x <= -1, defined by Ai'(x) = N(x)·cos(φ(x)), Bi'(x) = N(x)·sin(φ(x)).
 * Same three-region z as deriv_modulus; tables aph0/aph1/aph2.
 * val = 3π/4 − x·√(−x)·(−0.625+cheb); note 3π/4 vs π/4 for the value phase. */
DEVICE_FUNC slc_result slc_airy_deriv_phase(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_type p_val, p_err;
    if (x <= SLC_TYPE(-4.0)) {
        const slc_type z = SLC_TYPE(128.0) / (x*x*x) + SLC_TYPE(1.0);
        const slc_type aph0[15] = slc_type[15](
            SLC_TYPE(-0.0855849241130933257),
            SLC_TYPE( 0.0011214378867065261),
            SLC_TYPE( 0.0000042721029353664),
            SLC_TYPE( 0.0000000817607381483),
            SLC_TYPE( 0.0000000033907645000),
            SLC_TYPE( 0.0000000002253264423),
            SLC_TYPE( 0.0000000000206284209),
            SLC_TYPE( 0.0000000000023858763),
            SLC_TYPE( 0.0000000000003301618),
            SLC_TYPE( 0.0000000000000527010),
            SLC_TYPE( 0.0000000000000094555),
            SLC_TYPE( 0.0000000000000018709),
            SLC_TYPE( 0.0000000000000004024),
            SLC_TYPE( 0.0000000000000000930),
            SLC_TYPE( 0.0000000000000000229)
        );
        SLC_CHEB_EVAL(p_val, p_err, aph0, 15, z);
    } else if (x <= SLC_TYPE(-2.0)) {
        const slc_type z = (SLC_TYPE(128.0) / (x*x*x) + SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type aph1[22] = slc_type[22](
            SLC_TYPE(-0.1024172908077571694),
            SLC_TYPE( 0.0071697275146591248),
            SLC_TYPE( 0.0001209959363122329),
            SLC_TYPE( 0.0000073361512841220),
            SLC_TYPE( 0.0000007535382954272),
            SLC_TYPE( 0.0000001041478171741),
            SLC_TYPE( 0.0000000174358728519),
            SLC_TYPE( 0.0000000033399795033),
            SLC_TYPE( 0.0000000007073075174),
            SLC_TYPE( 0.0000000001619187515),
            SLC_TYPE( 0.0000000000394539982),
            SLC_TYPE( 0.0000000000101192282),
            SLC_TYPE( 0.0000000000027092778),
            SLC_TYPE( 0.0000000000007523806),
            SLC_TYPE( 0.0000000000002156369),
            SLC_TYPE( 0.0000000000000635283),
            SLC_TYPE( 0.0000000000000191757),
            SLC_TYPE( 0.0000000000000059143),
            SLC_TYPE( 0.0000000000000018597),
            SLC_TYPE( 0.0000000000000005950),
            SLC_TYPE( 0.0000000000000001934),
            SLC_TYPE( 0.0000000000000000638)
        );
        SLC_CHEB_EVAL(p_val, p_err, aph1, 22, z);
    } else {
        const slc_type z = (SLC_TYPE(16.0) / (x*x*x) + SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type aph2[32] = slc_type[32](
            SLC_TYPE(-0.2057088719781465107),
            SLC_TYPE( 0.0422196961357771922),
            SLC_TYPE( 0.0020482560511207275),
            SLC_TYPE( 0.0002607800735165006),
            SLC_TYPE( 0.0000474824268004729),
            SLC_TYPE( 0.0000105102756431612),
            SLC_TYPE( 0.0000026353534014668),
            SLC_TYPE( 0.0000007208824863499),
            SLC_TYPE( 0.0000002103236664473),
            SLC_TYPE( 0.0000000644975634555),
            SLC_TYPE( 0.0000000205802377264),
            SLC_TYPE( 0.0000000067836273921),
            SLC_TYPE( 0.0000000022974015284),
            SLC_TYPE( 0.0000000007961306765),
            SLC_TYPE( 0.0000000002813860610),
            SLC_TYPE( 0.0000000001011749057),
            SLC_TYPE( 0.0000000000369306738),
            SLC_TYPE( 0.0000000000136615066),
            SLC_TYPE( 0.0000000000051142751),
            SLC_TYPE( 0.0000000000019351689),
            SLC_TYPE( 0.0000000000007393607),
            SLC_TYPE( 0.0000000000002849792),
            SLC_TYPE( 0.0000000000001107281),
            SLC_TYPE( 0.0000000000000433412),
            SLC_TYPE( 0.0000000000000170801),
            SLC_TYPE( 0.0000000000000067733),
            SLC_TYPE( 0.0000000000000027017),
            SLC_TYPE( 0.0000000000000010835),
            SLC_TYPE( 0.0000000000000004367),
            SLC_TYPE( 0.0000000000000001769),
            SLC_TYPE( 0.0000000000000000719),
            SLC_TYPE( 0.0000000000000000294)
        );
        SLC_CHEB_EVAL(p_val, p_err, aph2, 32, z);
    }
    const slc_type p   = SLC_TYPE(-0.625) + p_val;
    const slc_type sqx = sqrt(-x);
    const slc_type val = SLC_TYPE(3.0*M_PI*0.25) - x * sqx * p;
    const slc_type rel = (FABS(p_val) > SLC_TYPE(0.0)) ? FABS(p_err / p_val) : SLC_TYPE(0.0);
    return SLC_RESULT(val, FABS(val) * (eps_mach + rel));
}

/* Scaled Ai' evaluator for x >= 1: Ai'_scaled(x) = Ai'(x)·exp(2x^(3/2)/3).
 * Two regions: 1<=x<=4 (aip1[25], z=(16/(x·√x)−9)/7), x>4 (aip2[15], z=16/(x·√x)−1).
 * val = −(0.28125+cheb)·x^(1/4); note negative sign (Ai' is negative for large x). */
DEVICE_FUNC slc_result slc_airy_aide(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    const slc_type sqx = sqrt(x);
    const slc_type s   = sqrt(sqx);  /* x^(1/4) */
    slc_type c_val, c_err;
    if (x <= SLC_TYPE(4.0)) {
        const slc_type z = (SLC_TYPE(16.0) / (x * sqx) - SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type aip1[25] = slc_type[25](
            SLC_TYPE( 0.0358865097808301538),
            SLC_TYPE( 0.0114668575627764899),
            SLC_TYPE(-0.0007592073583861400),
            SLC_TYPE( 0.0000869517610893841),
            SLC_TYPE(-0.0000128237294298592),
            SLC_TYPE( 0.0000022062695681038),
            SLC_TYPE(-0.0000004222295185921),
            SLC_TYPE( 0.0000000874686415726),
            SLC_TYPE(-0.0000000192773588418),
            SLC_TYPE( 0.0000000044668460054),
            SLC_TYPE(-0.0000000010790108052),
            SLC_TYPE( 0.0000000002700029447),
            SLC_TYPE(-0.0000000000696480108),
            SLC_TYPE( 0.0000000000184489907),
            SLC_TYPE(-0.0000000000050027817),
            SLC_TYPE( 0.0000000000013852243),
            SLC_TYPE(-0.0000000000003908218),
            SLC_TYPE( 0.0000000000001121536),
            SLC_TYPE(-0.0000000000000326862),
            SLC_TYPE( 0.0000000000000096619),
            SLC_TYPE(-0.0000000000000028935),
            SLC_TYPE( 0.0000000000000008770),
            SLC_TYPE(-0.0000000000000002688),
            SLC_TYPE( 0.0000000000000000832),
            SLC_TYPE(-0.0000000000000000260)
        );
        SLC_CHEB_EVAL(c_val, c_err, aip1, 25, z);
    } else {
        const slc_type z = SLC_TYPE(16.0) / (x * sqx) - SLC_TYPE(1.0);
        const slc_type aip2[15] = slc_type[15](
            SLC_TYPE( 0.0065457691989713757),
            SLC_TYPE( 0.0023833724120774592),
            SLC_TYPE(-0.0000430700770220586),
            SLC_TYPE( 0.0000015629125858629),
            SLC_TYPE(-0.0000000815417186163),
            SLC_TYPE( 0.0000000054103738057),
            SLC_TYPE(-0.0000000004284130883),
            SLC_TYPE( 0.0000000000389497963),
            SLC_TYPE(-0.0000000000039623161),
            SLC_TYPE( 0.0000000000004428184),
            SLC_TYPE(-0.0000000000000536297),
            SLC_TYPE( 0.0000000000000069650),
            SLC_TYPE(-0.0000000000000009620),
            SLC_TYPE( 0.0000000000000001403),
            SLC_TYPE(-0.0000000000000000215)
        );
        SLC_CHEB_EVAL(c_val, c_err, aip2, 15, z);
    }
    const slc_type val = -(SLC_TYPE(0.28125) + c_val) * s;
    return SLC_RESULT(val, c_err * s + eps_mach * FABS(val));
}

/* Scaled Bi' evaluator for x >= 2: Bi'_scaled(x) = Bi'(x)·exp(-2x^(3/2)/3).
 * Two regions: 2<=x<4 (bip1[24], z=ATR/(x·√x)+BTR), x>=4 (bip2[29], z=16/(x·√x)-1).
 * val = +(0.625+cheb)·x^(1/4); note positive sign and multiply (vs divide) unlike slc_airy_bie. */
DEVICE_FUNC slc_result slc_airy_bide(slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    const slc_type sqx = sqrt(x);
    const slc_type s   = sqrt(sqx);  /* x^(1/4) */
    slc_type c_val, c_err;
    if (x < SLC_TYPE(4.0)) {
        const slc_type ATR = SLC_TYPE(8.7506905708484345);
        const slc_type BTR = SLC_TYPE(-2.0938363213560543);
        const slc_type z   = ATR / (x * sqx) + BTR;
        const slc_type bip1[24] = slc_type[24](
            SLC_TYPE(-0.1729187351079553719),
            SLC_TYPE(-0.0149358492984694364),
            SLC_TYPE(-0.0005471104951678566),
            SLC_TYPE( 0.0001537966292958408),
            SLC_TYPE( 0.0000154353476192179),
            SLC_TYPE(-0.0000065434113851906),
            SLC_TYPE( 0.0000003728082407879),
            SLC_TYPE( 0.0000002072078388189),
            SLC_TYPE(-0.0000000658173336470),
            SLC_TYPE( 0.0000000074926746354),
            SLC_TYPE( 0.0000000011101336884),
            SLC_TYPE(-0.0000000007265140553),
            SLC_TYPE( 0.0000000001782723560),
            SLC_TYPE(-0.0000000000217346352),
            SLC_TYPE(-0.0000000000020302035),
            SLC_TYPE( 0.0000000000019311827),
            SLC_TYPE(-0.0000000000006044953),
            SLC_TYPE( 0.0000000000001209450),
            SLC_TYPE(-0.0000000000000125109),
            SLC_TYPE(-0.0000000000000019917),
            SLC_TYPE( 0.0000000000000015154),
            SLC_TYPE(-0.0000000000000004977),
            SLC_TYPE( 0.0000000000000001155),
            SLC_TYPE(-0.0000000000000000186)
        );
        SLC_CHEB_EVAL(c_val, c_err, bip1, 24, z);
    } else {
        const slc_type z = SLC_TYPE(16.0) / (x * sqx) - SLC_TYPE(1.0);
        const slc_type bip2[29] = slc_type[29](
            SLC_TYPE(-0.13269705443526630495),
            SLC_TYPE(-0.00568443626045977481),
            SLC_TYPE(-0.00015643601119611610),
            SLC_TYPE(-0.00001136737203679562),
            SLC_TYPE(-0.00000143464350991284),
            SLC_TYPE(-0.00000018098531185164),
            SLC_TYPE( 0.00000000926177343611),
            SLC_TYPE( 0.00000001710005490721),
            SLC_TYPE( 0.00000000476698163504),
            SLC_TYPE(-0.00000000035195022023),
            SLC_TYPE(-0.00000000058890614316),
            SLC_TYPE(-0.00000000006678499608),
            SLC_TYPE( 0.00000000006395565102),
            SLC_TYPE( 0.00000000001554529427),
            SLC_TYPE(-0.00000000000792397000),
            SLC_TYPE(-0.00000000000258326243),
            SLC_TYPE( 0.00000000000121655048),
            SLC_TYPE( 0.00000000000038707207),
            SLC_TYPE(-0.00000000000022487045),
            SLC_TYPE(-0.00000000000004953477),
            SLC_TYPE( 0.00000000000004563782),
            SLC_TYPE( 0.00000000000000332998),
            SLC_TYPE(-0.00000000000000921750),
            SLC_TYPE( 0.00000000000000094157),
            SLC_TYPE( 0.00000000000000167154),
            SLC_TYPE(-0.00000000000000055134),
            SLC_TYPE(-0.00000000000000022369),
            SLC_TYPE( 0.00000000000000017487),
            SLC_TYPE( 0.00000000000000000207)
        );
        SLC_CHEB_EVAL(c_val, c_err, bip2, 29, z);
    }
    const slc_type val = s * (SLC_TYPE(0.625) + c_val);
    return SLC_RESULT(val, s * c_err + eps_mach * FABS(val));
}

DEVICE_FUNC slc_result slc_sf_airy_Ai_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_result sc = slc_sf_airy_Ai_scaled_r(compute_err, x);
    if (x > SLC_TYPE(0.0)) {
        const slc_type x32 = x * sqrt(x);
        const slc_type s   = exp(SLC_TYPE(-2.0/3.0) * x32);
        const slc_type val = sc.x * s;
        const slc_type err = compute_err
                           ? sc.y * s + FABS(val) * x32 * eps_mach + eps_mach * FABS(val)
                           : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    return sc;
}
DEVICE_FUNC slc_type slc_sf_airy_Ai(slc_type x) { return slc_sf_airy_Ai_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_airy_Ai_deriv_scaled_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (x < SLC_TYPE(-1.0)) {
        slc_result ampl = slc_airy_deriv_modulus(x);
        slc_result phi  = slc_airy_deriv_phase(x);
        slc_type   c    = cos(phi.x);
        slc_type   val  = ampl.x * c;
        /* GSL error: |val·phi_err| + |cos(phi)·ampl_err|; note phi propagates as val, not -sin(phi) */
        slc_type   err  = compute_err
                        ? FABS(val * phi.y) + FABS(c * ampl.y) + eps_mach * FABS(val)
                        : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x <= SLC_TYPE(1.0)) {
        const slc_type x3 = x * x * x;
        const slc_type x2 = x * x;
        /* aif/aig from airy_der.c — different tables than the Ai value function in airy.c */
        const slc_type aif[8] = slc_type[8](
            SLC_TYPE(0.10527461226531408809),
            SLC_TYPE(0.01183613628152997844),
            SLC_TYPE(0.00012328104173225664),
            SLC_TYPE(0.00000062261225638140),
            SLC_TYPE(0.00000000185298887844),
            SLC_TYPE(0.00000000000363328873),
            SLC_TYPE(0.00000000000000504622),
            SLC_TYPE(0.00000000000000000522)
        );
        const slc_type aig[9] = slc_type[9](
            SLC_TYPE(0.021233878150918666852),
            SLC_TYPE(0.086315930335214406752),
            SLC_TYPE(0.001797594720383231358),
            SLC_TYPE(0.000014265499875550693),
            SLC_TYPE(0.000000059437995283683),
            SLC_TYPE(0.000000000152403366479),
            SLC_TYPE(0.000000000000264587660),
            SLC_TYPE(0.000000000000000331562),
            SLC_TYPE(0.000000000000000000314)
        );
        slc_type c0_val, c0_err, c1_val, c1_err;
        SLC_CHEB_EVAL(c0_val, c0_err, aif, 8, x3);
        SLC_CHEB_EVAL(c1_val, c1_err, aig, 9, x3);
        slc_type val = (x2 * (SLC_TYPE(0.125) + c0_val) - c1_val) - SLC_TYPE(0.25);
        slc_type err = compute_err
                     ? FABS(x2 * c0_err) + c1_err + eps_mach * FABS(val)
                     : SLC_TYPE(0.0);
        if (x > SLC_TYPE(0.0)) {
            const slc_type scale = exp(SLC_TYPE(2.0/3.0) * x * sqrt(x));
            val *= scale;
            err *= scale;
        }
        return SLC_RESULT(val, err);
    }
    else {
        slc_result r = slc_airy_aide(x);
        return SLC_RESULT(r.x, compute_err ? r.y : SLC_TYPE(0.0));
    }
}
DEVICE_FUNC slc_type slc_sf_airy_Ai_deriv_scaled(slc_type x) { return slc_sf_airy_Ai_deriv_scaled_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_airy_Ai_deriv_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_result sc = slc_sf_airy_Ai_deriv_scaled_r(compute_err, x);
    if (x > SLC_TYPE(0.0)) {
        const slc_type x32 = x * sqrt(x);
        const slc_type s   = exp(SLC_TYPE(-2.0/3.0) * x32);
        const slc_type val = sc.x * s;
        const slc_type err = compute_err
                           ? sc.y * s + FABS(val) * x32 * eps_mach + eps_mach * FABS(val)
                           : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    return sc;
}
DEVICE_FUNC slc_type slc_sf_airy_Ai_deriv(slc_type x) { return slc_sf_airy_Ai_deriv_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_airy_Bi_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_result sc = slc_sf_airy_Bi_scaled_r(compute_err, x);
    if (x > SLC_TYPE(0.0)) {
        const slc_type x32 = x * sqrt(x);
        const slc_type s   = exp(SLC_TYPE(2.0/3.0) * x32);
        const slc_type val = sc.x * s;
        /* exp rounding error: |1.5·(2/3·x^(3/2))·ε·val| = x^(3/2)·ε·|val| (GSL Bi_e x>2 formula) */
        const slc_type err = compute_err
                           ? sc.y * s + x32 * eps_mach * FABS(val) + eps_mach * FABS(val)
                           : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    return sc;
}
DEVICE_FUNC slc_type slc_sf_airy_Bi(slc_type x) { return slc_sf_airy_Bi_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_airy_Bi_deriv_scaled_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (x < SLC_TYPE(-1.0)) {
        slc_result ampl = slc_airy_deriv_modulus(x);
        slc_result phi  = slc_airy_deriv_phase(x);
        slc_type   s    = sin(phi.x);
        slc_type   val  = ampl.x * s;
        slc_type   err  = compute_err
                        ? FABS(val * phi.y) + FABS(s * ampl.y) + eps_mach * FABS(val)
                        : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(1.0)) {
        const slc_type x3 = x * x * x;
        const slc_type x2 = x * x;
        /* bif/big from airy_der.c — different tables than the Bi value function in airy.c */
        const slc_type bif[8] = slc_type[8](
            SLC_TYPE(0.1153536790828570243),
            SLC_TYPE(0.0205007894049192875),
            SLC_TYPE(0.0002135290278902876),
            SLC_TYPE(0.0000010783960614677),
            SLC_TYPE(0.0000000032094708833),
            SLC_TYPE(0.0000000000062930407),
            SLC_TYPE(0.0000000000000087403),
            SLC_TYPE(0.0000000000000000090)
        );
        const slc_type big[9] = slc_type[9](
            SLC_TYPE(-0.097196440416443537390),
            SLC_TYPE( 0.149503576843167066571),
            SLC_TYPE( 0.003113525387121326042),
            SLC_TYPE( 0.000024708570579821297),
            SLC_TYPE( 0.000000102949627731379),
            SLC_TYPE( 0.000000000263970373987),
            SLC_TYPE( 0.000000000000458279271),
            SLC_TYPE( 0.000000000000000574283),
            SLC_TYPE( 0.000000000000000000544)
        );
        slc_type c0_val, c0_err, c1_val, c1_err;
        SLC_CHEB_EVAL(c0_val, c0_err, bif, 8, x3);
        SLC_CHEB_EVAL(c1_val, c1_err, big, 9, x3);
        slc_type val = x2 * (c0_val + SLC_TYPE(0.25)) + c1_val + SLC_TYPE(0.5);
        slc_type err = compute_err
                     ? x2 * c0_err + c1_err + eps_mach * FABS(val)
                     : SLC_TYPE(0.0);
        if (x > SLC_TYPE(0.0)) {
            const slc_type scale = exp(SLC_TYPE(-2.0/3.0) * x * sqrt(x));
            val *= scale;
            err *= scale;
        }
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(2.0)) {
        const slc_type x3  = x * x * x;
        const slc_type x2  = x * x;
        const slc_type z   = (SLC_TYPE(2.0) * x3 - SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type s   = exp(SLC_TYPE(-2.0/3.0) * x * sqrt(x));
        /* bif2/big2 from airy_der.c — different tables than the Bi value function in airy.c */
        const slc_type bif2[10] = slc_type[10](
            SLC_TYPE(0.323493987603522033521),
            SLC_TYPE(0.086297871535563559139),
            SLC_TYPE(0.002994025552655397426),
            SLC_TYPE(0.000051430528364661637),
            SLC_TYPE(0.000000525840250036811),
            SLC_TYPE(0.000000003561751373958),
            SLC_TYPE(0.000000000017146864007),
            SLC_TYPE(0.000000000000061663520),
            SLC_TYPE(0.000000000000000171911),
            SLC_TYPE(0.000000000000000000382)
        );
        const slc_type big2[10] = slc_type[10](
            SLC_TYPE(1.6062999463621294578),
            SLC_TYPE(0.7449088819876088652),
            SLC_TYPE(0.0470138738610277380),
            SLC_TYPE(0.0012284422062548239),
            SLC_TYPE(0.0000173222412256624),
            SLC_TYPE(0.0000001521901652368),
            SLC_TYPE(0.0000000009113560249),
            SLC_TYPE(0.0000000000039547918),
            SLC_TYPE(0.0000000000000130017),
            SLC_TYPE(0.0000000000000000335)
        );
        slc_type c0_val, c0_err, c1_val, c1_err;
        SLC_CHEB_EVAL(c0_val, c0_err, bif2, 10, z);
        SLC_CHEB_EVAL(c1_val, c1_err, big2, 10, z);
        slc_type val = s * (x2 * (SLC_TYPE(0.25) + c0_val) + SLC_TYPE(0.5) + c1_val);
        slc_type err = compute_err
                     ? s * (x2 * c0_err + c1_err) + eps_mach * FABS(val)
                     : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        slc_result r = slc_airy_bide(x);
        return SLC_RESULT(r.x, compute_err ? r.y : SLC_TYPE(0.0));
    }
}
DEVICE_FUNC slc_type slc_sf_airy_Bi_deriv_scaled(slc_type x) { return slc_sf_airy_Bi_deriv_scaled_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_airy_Bi_deriv_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_result sc = slc_sf_airy_Bi_deriv_scaled_r(compute_err, x);
    if (x > SLC_TYPE(0.0)) {
        const slc_type x32 = x * sqrt(x);
        const slc_type s   = exp(SLC_TYPE(2.0/3.0) * x32);
        const slc_type val = sc.x * s;
        const slc_type err = compute_err
                           ? sc.y * s + x32 * eps_mach * FABS(val) + eps_mach * FABS(val)
                           : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    return sc;
}
DEVICE_FUNC slc_type slc_sf_airy_Bi_deriv(slc_type x) { return slc_sf_airy_Bi_deriv_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_airy_Ai_scaled_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (x < SLC_TYPE(-1.0)) {
        slc_result mod   = slc_airy_modulus(x);
        slc_result theta = slc_airy_phase(x);
        slc_type   c     = cos(theta.x);
        slc_type   val   = mod.x * c;
        slc_type   err   = compute_err
                         ? mod.x * FABS(sin(theta.x)) * theta.y
                           + FABS(c) * mod.y
                           + eps_mach * FABS(val)
                         : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x <= SLC_TYPE(1.0)) {
        const slc_type z = x * x * x;
        const slc_type aif[9] = slc_type[9](
            SLC_TYPE(-0.03797135849666999750),
            SLC_TYPE( 0.05919188853726363857),
            SLC_TYPE( 0.00098629280577279975),
            SLC_TYPE( 0.00000684884381907656),
            SLC_TYPE( 0.00000002594202596219),
            SLC_TYPE( 0.00000000006176612774),
            SLC_TYPE( 0.00000000000010092454),
            SLC_TYPE( 0.00000000000000012014),
            SLC_TYPE( 0.00000000000000000010)
        );
        const slc_type aig[8] = slc_type[8](
            SLC_TYPE(0.01815236558116127),
            SLC_TYPE(0.02157256316601076),
            SLC_TYPE(0.00025678356987483),
            SLC_TYPE(0.00000142652141197),
            SLC_TYPE(0.00000000457211492),
            SLC_TYPE(0.00000000000952517),
            SLC_TYPE(0.00000000000001392),
            SLC_TYPE(0.00000000000000001)
        );
        slc_type c0_val, c0_err, c1_val, c1_err;
        SLC_CHEB_EVAL(c0_val, c0_err, aif, 9, z);
        SLC_CHEB_EVAL(c1_val, c1_err, aig, 8, z);
        slc_type val = SLC_TYPE(0.375) + (c0_val - x * (SLC_TYPE(0.25) + c1_val));
        slc_type err = compute_err
                     ? c0_err + FABS(x * c1_err) + eps_mach * FABS(val)
                     : SLC_TYPE(0.0);
        if (x > SLC_TYPE(0.0)) {
            const slc_type scale = exp(SLC_TYPE(2.0/3.0) * sqrt(z));
            val *= scale;
            err *= scale;
        }
        return SLC_RESULT(val, err);
    }
    else {
        slc_result r = slc_airy_aie(x);
        return SLC_RESULT(r.x, compute_err ? r.y : SLC_TYPE(0.0));
    }
}
DEVICE_FUNC slc_type slc_sf_airy_Ai_scaled(slc_type x) { return slc_sf_airy_Ai_scaled_r(false, x).x; }

DEVICE_FUNC slc_result slc_sf_airy_Bi_scaled_r(bool compute_err, slc_type x)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (x < SLC_TYPE(-1.0)) {
        slc_result mod   = slc_airy_modulus(x);
        slc_result theta = slc_airy_phase(x);
        slc_type   s     = sin(theta.x);
        slc_type   val   = mod.x * s;
        slc_type   err   = compute_err
                         ? mod.x * FABS(cos(theta.x)) * theta.y
                           + FABS(s) * mod.y
                           + eps_mach * FABS(val)
                         : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else if (x < SLC_TYPE(1.0)) {
        const slc_type z = x * x * x;
        const slc_type bif[9] = slc_type[9](
            SLC_TYPE(-0.01673021647198664948),
            SLC_TYPE( 0.10252335834249445610),
            SLC_TYPE( 0.00170830925073815165),
            SLC_TYPE( 0.00001186254546774468),
            SLC_TYPE( 0.00000004493290701779),
            SLC_TYPE( 0.00000000010698207143),
            SLC_TYPE( 0.00000000000017480643),
            SLC_TYPE( 0.00000000000000020810),
            SLC_TYPE( 0.00000000000000000018)
        );
        const slc_type big[8] = slc_type[8](
            SLC_TYPE(0.02246622324857452),
            SLC_TYPE(0.03736477545301955),
            SLC_TYPE(0.00044476218957212),
            SLC_TYPE(0.00000247080756363),
            SLC_TYPE(0.00000000791913533),
            SLC_TYPE(0.00000000001649807),
            SLC_TYPE(0.00000000000002411),
            SLC_TYPE(0.00000000000000002)
        );
        slc_type c0_val, c0_err, c1_val, c1_err;
        SLC_CHEB_EVAL(c0_val, c0_err, bif, 9, z);
        SLC_CHEB_EVAL(c1_val, c1_err, big, 8, z);
        slc_type val = SLC_TYPE(0.625) + c0_val + x * (SLC_TYPE(0.4375) + c1_val);
        slc_type err = compute_err
                     ? c0_err + FABS(x * c1_err) + eps_mach * FABS(val)
                     : SLC_TYPE(0.0);
        if (x > SLC_TYPE(0.0)) {
            const slc_type scale = exp(SLC_TYPE(-2.0/3.0) * sqrt(z));
            val *= scale;
            err *= scale;
        }
        return SLC_RESULT(val, err);
    }
    else if (x <= SLC_TYPE(2.0)) {
        const slc_type x3  = x * x * x;
        const slc_type z   = (SLC_TYPE(2.0) * x3 - SLC_TYPE(9.0)) / SLC_TYPE(7.0);
        const slc_type s   = exp(SLC_TYPE(-2.0/3.0) * sqrt(x3));
        const slc_type bif2[10] = slc_type[10](
            SLC_TYPE(0.0998457269381604100),
            SLC_TYPE(0.4786249778630055380),
            SLC_TYPE(0.0251552119604330118),
            SLC_TYPE(0.0005820693885232645),
            SLC_TYPE(0.0000074997659644377),
            SLC_TYPE(0.0000000613460287034),
            SLC_TYPE(0.0000000003462753885),
            SLC_TYPE(0.0000000000014288910),
            SLC_TYPE(0.0000000000000044962),
            SLC_TYPE(0.0000000000000000111)
        );
        const slc_type big2[10] = slc_type[10](
            SLC_TYPE(0.033305662145514340),
            SLC_TYPE(0.161309215123197068),
            SLC_TYPE(0.0063190073096134286),
            SLC_TYPE(0.0001187904568162517),
            SLC_TYPE(0.0000013045345886200),
            SLC_TYPE(0.0000000093741259955),
            SLC_TYPE(0.0000000000474580188),
            SLC_TYPE(0.0000000000001783107),
            SLC_TYPE(0.0000000000000005167),
            SLC_TYPE(0.0000000000000000011)
        );
        slc_type c0_val, c0_err, c1_val, c1_err;
        SLC_CHEB_EVAL(c0_val, c0_err, bif2, 10, z);
        SLC_CHEB_EVAL(c1_val, c1_err, big2, 10, z);
        slc_type val = s * (SLC_TYPE(1.125) + c0_val + x * (SLC_TYPE(0.625) + c1_val));
        slc_type err = compute_err
                     ? s * (c0_err + FABS(x * c1_err)) + eps_mach * FABS(val)
                     : SLC_TYPE(0.0);
        return SLC_RESULT(val, err);
    }
    else {
        slc_result r = slc_airy_bie(x);
        return SLC_RESULT(r.x, compute_err ? r.y : SLC_TYPE(0.0));
    }
}
DEVICE_FUNC slc_type slc_sf_airy_Bi_scaled(slc_type x) { return slc_sf_airy_Bi_scaled_r(false, x).x; }

/* [A&S 10.4.105] asymptotic approximation for the s-th zero of Ai/Bi.
 * z = (3π/8)·(4s-1) for Ai zeros, (3π/8)·(4s-3) for Bi zeros.
 * Returns -zero_f(z) as the zero location. */
DEVICE_FUNC slc_type slc_airy_zero_f(slc_type z)
{
    const slc_type pre = pow(z, SLC_TYPE(2.0/3.0));
    const slc_type zi2 = SLC_TYPE(1.0) / (z * z);
    const slc_type zi4 = zi2 * zi2;
    const slc_type t1  =  SLC_TYPE(5.0/48.0)               * zi2;
    const slc_type t2  = -SLC_TYPE(5.0/36.0)               * zi4;
    const slc_type t3  =  SLC_TYPE(77125.0/82944.0)        * zi4 * zi2;
    const slc_type t4  = -SLC_TYPE(108056875.0/6967296.0)  * zi4 * zi4;
    return pre * (SLC_TYPE(1.0) + t1 + t2 + t3 + t4);
}

DEVICE_FUNC slc_result slc_sf_airy_zero_Ai_r(bool compute_err, slc_uint_type s)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (s == slc_uint_type(0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (s <= slc_uint_type(100)) {
        const slc_type table[101] = slc_type[101](
            SLC_TYPE(0.0),
            SLC_TYPE(-2.3381074104597670385),
            SLC_TYPE(-4.087949444130970617),
            SLC_TYPE(-5.520559828095551059),
            SLC_TYPE(-6.786708090071758999),
            SLC_TYPE(-7.944133587120853123),
            SLC_TYPE(-9.022650853340980380),
            SLC_TYPE(-10.04017434155808593),
            SLC_TYPE(-11.00852430373326289),
            SLC_TYPE(-11.93601556323626252),
            SLC_TYPE(-12.82877675286575720),
            SLC_TYPE(-13.69148903521071793),
            SLC_TYPE(-14.52782995177533498),
            SLC_TYPE(-15.34075513597799686),
            SLC_TYPE(-16.13268515694577144),
            SLC_TYPE(-16.90563399742994263),
            SLC_TYPE(-17.661300105697057509),
            SLC_TYPE(-18.401132599207115416),
            SLC_TYPE(-19.126380474246952144),
            SLC_TYPE(-19.838129891721499701),
            SLC_TYPE(-20.537332907677566360),
            SLC_TYPE(-21.224829943642096955),
            SLC_TYPE(-21.901367595585130707),
            SLC_TYPE(-22.567612917496502831),
            SLC_TYPE(-23.224165001121681061),
            SLC_TYPE(-23.871564455535918567),
            SLC_TYPE(-24.510301236589677490),
            SLC_TYPE(-25.140821166148963748),
            SLC_TYPE(-25.763531400982756459),
            SLC_TYPE(-26.378805052137232374),
            SLC_TYPE(-26.986985111606367686),
            SLC_TYPE(-27.588387809882444812),
            SLC_TYPE(-28.183305502632644923),
            SLC_TYPE(-28.772009165237435382),
            SLC_TYPE(-29.354750558766287963),
            SLC_TYPE(-29.931764119086555913),
            SLC_TYPE(-30.503268611418505287),
            SLC_TYPE(-31.069468585183755604),
            SLC_TYPE(-31.63055565801265934),
            SLC_TYPE(-32.18670965295205069),
            SLC_TYPE(-32.73809960900026913),
            SLC_TYPE(-33.28488468190140188),
            SLC_TYPE(-33.82721494950865194),
            SLC_TYPE(-34.36523213386365906),
            SLC_TYPE(-34.89907025034531210),
            SLC_TYPE(-35.42885619274788846),
            SLC_TYPE(-35.95471026189862926),
            SLC_TYPE(-36.47674664437480896),
            SLC_TYPE(-36.99507384699450161),
            SLC_TYPE(-37.50979509200501613),
            SLC_TYPE(-38.02100867725525443),
            SLC_TYPE(-38.52880830509424882),
            SLC_TYPE(-39.03328338327251391),
            SLC_TYPE(-39.53451930072301805),
            SLC_TYPE(-40.03259768075417603),
            SLC_TYPE(-40.52759661388971821),
            SLC_TYPE(-41.01959087233248966),
            SLC_TYPE(-41.50865210780525018),
            SLC_TYPE(-41.99484903432643004),
            SLC_TYPE(-42.47824759730839188),
            SLC_TYPE(-42.95891113021656009),
            SLC_TYPE(-43.43690049989685412),
            SLC_TYPE(-43.91227424156370168),
            SLC_TYPE(-44.38508868433939023),
            SLC_TYPE(-44.85539806814583243),
            SLC_TYPE(-45.32325465267043011),
            SLC_TYPE(-45.78870881905730086),
            SLC_TYPE(-46.25180916491254629),
            SLC_TYPE(-46.71260259315651633),
            SLC_TYPE(-47.17113439520631705),
            SLC_TYPE(-47.62744832892739292),
            SLC_TYPE(-48.08158669175325711),
            SLC_TYPE(-48.53359038933679845),
            SLC_TYPE(-48.98349900006458366),
            SLC_TYPE(-49.43135083573678341),
            SLC_TYPE(-49.87718299868941729),
            SLC_TYPE(-50.32103143561221860),
            SLC_TYPE(-50.76293098829428522),
            SLC_TYPE(-51.20291544151056412),
            SLC_TYPE(-51.64101756824489758),
            SLC_TYPE(-52.07726917242964943),
            SLC_TYPE(-52.51170112936766183),
            SLC_TYPE(-52.94434342398931824),
            SLC_TYPE(-53.37522518708567514),
            SLC_TYPE(-53.80437472964785717),
            SLC_TYPE(-54.23181957543308298),
            SLC_TYPE(-54.65758649186871111),
            SLC_TYPE(-55.08170151939748312),
            SLC_TYPE(-55.50418999935962251),
            SLC_TYPE(-55.92507660050055598),
            SLC_TYPE(-56.34438534418670066),
            SLC_TYPE(-56.76213962840595327),
            SLC_TYPE(-57.17836225062417808),
            SLC_TYPE(-57.59307542956407782),
            SLC_TYPE(-58.00630082596830627),
            SLC_TYPE(-58.41805956240450934),
            SLC_TYPE(-58.82837224216613231),
            SLC_TYPE(-59.23725896731927534),
            SLC_TYPE(-59.64473935594259360),
            SLC_TYPE(-60.05083255860419805),
            SLC_TYPE(-60.45555727411669871)
        );
        slc_type val = table[s];
        return SLC_RESULT(val, compute_err ? eps_mach * FABS(val) : SLC_TYPE(0.0));
    }
    /* asymptotic: A&S 10.4.105, z = (3π/8)·(4s−1) */
    slc_type z = SLC_TYPE(3.0*M_PI/8.0) * (SLC_TYPE(4.0) * SLC_TYPE(s) - SLC_TYPE(1.0));
    slc_type f = slc_airy_zero_f(z);
    return SLC_RESULT(-f, compute_err ? SLC_TYPE(2.0) * eps_mach * FABS(f) : SLC_TYPE(0.0));
}
DEVICE_FUNC slc_type slc_sf_airy_zero_Ai(slc_uint_type s) { return slc_sf_airy_zero_Ai_r(false, s).x; }

DEVICE_FUNC slc_result slc_sf_airy_zero_Bi_r(bool compute_err, slc_uint_type s)
{
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    if (s == slc_uint_type(0))
        return SLC_RESULT(SLC_NAN, SLC_TYPE(0.0));
    if (s <= slc_uint_type(100)) {
        const slc_type table[101] = slc_type[101](
            SLC_TYPE(0.0),
            SLC_TYPE(-1.173713222709127925),
            SLC_TYPE(-3.271093302836352716),
            SLC_TYPE(-4.830737841662015933),
            SLC_TYPE(-6.169852128310251260),
            SLC_TYPE(-7.376762079367763714),
            SLC_TYPE(-8.491948846509388013),
            SLC_TYPE(-9.538194379346238887),
            SLC_TYPE(-10.52991350670535792),
            SLC_TYPE(-11.47695355127877944),
            SLC_TYPE(-12.38641713858273875),
            SLC_TYPE(-13.26363952294180555),
            SLC_TYPE(-14.11275680906865779),
            SLC_TYPE(-14.93705741215416404),
            SLC_TYPE(-15.739210351190482771),
            SLC_TYPE(-16.521419550634379054),
            SLC_TYPE(-17.285531624581242533),
            SLC_TYPE(-18.033113287225001572),
            SLC_TYPE(-18.765508284480081041),
            SLC_TYPE(-19.483880132989234014),
            SLC_TYPE(-20.189244785396202420),
            SLC_TYPE(-20.882495994193175768),
            SLC_TYPE(-21.564425284712977653),
            SLC_TYPE(-22.235737881803385167),
            SLC_TYPE(-22.897065554219793474),
            SLC_TYPE(-23.548977079642448269),
            SLC_TYPE(-24.191986850649000086),
            SLC_TYPE(-24.826562012152892172),
            SLC_TYPE(-25.453128427085131994),
            SLC_TYPE(-26.072075698466804494),
            SLC_TYPE(-26.683761425120990449),
            SLC_TYPE(-27.288514830076298204),
            SLC_TYPE(-27.886639871735962459),
            SLC_TYPE(-28.478417925678661737),
            SLC_TYPE(-29.064110107777650305),
            SLC_TYPE(-29.643959295918396591),
            SLC_TYPE(-30.218191897047274645),
            SLC_TYPE(-30.787019397921766297),
            SLC_TYPE(-31.350639731255585371),
            SLC_TYPE(-31.90923848358456965),
            SLC_TYPE(-32.46298996683685318),
            SLC_TYPE(-33.01205817205683814),
            SLC_TYPE(-33.55659762084006113),
            SLC_TYPE(-34.09675412765602851),
            SLC_TYPE(-34.63266548426775468),
            SLC_TYPE(-35.16446207582101720),
            SLC_TYPE(-35.69226743681080479),
            SLC_TYPE(-36.21619875398748222),
            SLC_TYPE(-36.73636732230120657),
            SLC_TYPE(-37.25287895916828697),
            SLC_TYPE(-37.76583438165180116),
            SLC_TYPE(-38.27532955056003997),
            SLC_TYPE(-38.78145598496327279),
            SLC_TYPE(-39.28430105019802461),
            SLC_TYPE(-39.78394822205711298),
            SLC_TYPE(-40.28047732954369150),
            SLC_TYPE(-40.77396477829068148),
            SLC_TYPE(-41.26448375650675678),
            SLC_TYPE(-41.75210442510106287),
            SLC_TYPE(-42.23689409345656643),
            SLC_TYPE(-42.71891738216253539),
            SLC_TYPE(-43.19823637387693118),
            SLC_TYPE(-43.67491075336673948),
            SLC_TYPE(-44.14899793766617113),
            SLC_TYPE(-44.62055319719727274),
            SLC_TYPE(-45.08962976861312825),
            SLC_TYPE(-45.55627896004907928),
            SLC_TYPE(-46.02055024940102076),
            SLC_TYPE(-46.48249137619078661),
            SLC_TYPE(-46.94214842752602207),
            SLC_TYPE(-47.39956591861496210),
            SLC_TYPE(-47.85478686825452176),
            SLC_TYPE(-48.30785286967246692),
            SLC_TYPE(-48.75880415707066192),
            SLC_TYPE(-49.20767966818603897),
            SLC_TYPE(-49.65451710315861501),
            SLC_TYPE(-50.09935297997125482),
            SLC_TYPE(-50.54222268670364757),
            SLC_TYPE(-50.98316053082286586),
            SLC_TYPE(-51.42219978571468262),
            SLC_TYPE(-51.85937273464332870),
            SLC_TYPE(-52.29471071231240525),
            SLC_TYPE(-52.72824414418606069),
            SLC_TYPE(-53.16000258371716397),
            SLC_TYPE(-53.59001474761792882),
            SLC_TYPE(-54.01830854929815828),
            SLC_TYPE(-54.44491113058688729),
            SLC_TYPE(-54.86984889184461534),
            SLC_TYPE(-55.29314752056546491),
            SLC_TYPE(-55.71483201856140365),
            SLC_TYPE(-56.13492672781406761),
            SLC_TYPE(-56.55345535507366411),
            SLC_TYPE(-56.97044099527886475),
            SLC_TYPE(-57.38590615386647834),
            SLC_TYPE(-57.79987276803497897),
            SLC_TYPE(-58.21236222702161974),
            SLC_TYPE(-58.62339539144885603),
            SLC_TYPE(-59.03299261179210306),
            SLC_TYPE(-59.44117374601743460),
            SLC_TYPE(-59.84795817643466996),
            SLC_TYPE(-60.25336482580837088)
        );
        slc_type val = table[s];
        return SLC_RESULT(val, compute_err ? eps_mach * FABS(val) : SLC_TYPE(0.0));
    }
    /* asymptotic: A&S 10.4.105, z = (3π/8)·(4s−3) */
    slc_type z = SLC_TYPE(3.0*M_PI/8.0) * (SLC_TYPE(4.0) * SLC_TYPE(s) - SLC_TYPE(3.0));
    slc_type f = slc_airy_zero_f(z);
    return SLC_RESULT(-f, compute_err ? SLC_TYPE(2.0) * eps_mach * FABS(f) : SLC_TYPE(0.0));
}
DEVICE_FUNC slc_type slc_sf_airy_zero_Bi(slc_uint_type s) { return slc_sf_airy_zero_Bi_r(false, s).x; }


#undef SLC_CHEB_EVAL

#endif
