#ifndef _SLC_SPECFUNC_BESSEL_OLVER_INC_
#define _SLC_SPECFUNC_BESSEL_OLVER_INC_

/* =========================================================================
 * Olver uniform asymptotic helpers
 * GSL reference: bessel_olver.c
 * ========================================================================= */

/* --- Chebyshev evaluation helpers (Clenshaw recurrence, unrolled) ---
 * Each function takes the pre-transformed argument x∈[-1,1] and returns the
 * Chebyshev sum.  Caller is responsible for the argument transformation and
 * any post-multiplication.  Pattern matches the existing cheb helpers above. */

/* zofmzeta_a: order=19, x = 2*mzeta-1, range mzeta∈[0,1) */
DEVICE_FUNC slc_type slc_olver_cheb_zofmzeta_a(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.5375e-15);                           dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.06506e-14);                          dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.50150e-14);                          dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.84454e-14);                          dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.08593e-14);                          dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.22053e-14);                          dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.26468e-14);                          dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.57571e-14);                          dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.60971e-14);                          dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.357772e-13);                         dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.45034640e-11);                       dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.766537581e-10);                      dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.8310020e-12);                        dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.68016051691e-8);                     dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.0595602530419e-6);                   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000105927538148751);                dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0001715731377284693);                dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0228637617355380860);                dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.4896518224847036624);                dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(2.9332563730829348990);               /* j=0  */
}

/* zofmzeta_b: order=29, x = (2*mzeta-11)/9, range mzeta∈[1,10) */
DEVICE_FUNC slc_type slc_olver_cheb_zofmzeta_b(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.20e-16);                             dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.04e-16);                             dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.371e-15);                            dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.815e-15);                            dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.1689e-14);                           dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.7234e-14);                           dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.3414e-14);                           dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.81364e-13);                          dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.663986e-12);                         dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.111122e-12);                         dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.1209928e-11);                        dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.01682688e-10);                       dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.78825299e-10);                       dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.83860334e-10);                       dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.66980416e-10);                       dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.817692108e-9);                       dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.9803936132e-8);                      dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.46077514157e-7);                     dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.87189458020e-7);                     dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.049466715178e-6);                    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.189984487752e-6);                    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000014946669657805);                 dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000017406491576830);                 dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000106686807968315);                 dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.001201950338088875);                 dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.008990125336059704);                 dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.071111274777921604);                 dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.092050144486018425);                 dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(10.39808258825165581);                  dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(22.40725276466303489);                /* j=0  */
}

/* zofmzeta_c: order=10, x = 2*10^(3/2)/mzeta^(3/2)-1, range mzeta∈[10,∞); caller multiplies result by mzeta^(3/2) */
DEVICE_FUNC slc_type slc_olver_cheb_zofmzeta_c(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.23e-17);                             dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.192e-16);                            dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.46380e-14);                          dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.245878e-13);                         dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.94531643e-11);                       dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.561134833e-10);                      dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.14874099476e-8);                     dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.4656076569771e-6);                   dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000842866496282540);                dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0244856101686774245);                dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.3824761227122911500);               /* j=0  */
}

/* A3_lt1: order=39, x = 20*z/9-1, range z∈[0,0.9) */
DEVICE_FUNC slc_type slc_olver_cheb_A3_lt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.5583541594586723967261504321e-09);    dd = tmp; /* j=39 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.1347942579352613057675111787e-09);    dd = tmp; /* j=38 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.7478015858156185064152078434e-09);    dd = tmp; /* j=37 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.04166651771938038563454275883e-08);   dd = tmp; /* j=36 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.31619294542205876946742394494e-08);   dd = tmp; /* j=35 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.60058977893259856012119939554e-08);   dd = tmp; /* j=34 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.89732166352720474944407102940e-08);   dd = tmp; /* j=33 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.20915707933726481321465184207e-08);   dd = tmp; /* j=32 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.53925288725374047626589488217e-08);   dd = tmp; /* j=31 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.89125899697964696586521743928e-08);   dd = tmp; /* j=30 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.2694499457951844422299750661e-08);    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.6788925543159819135102047082e-08);    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.1256621998650164023254101585e-08);    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.6171250746798606260216486042e-08);    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.1623107567436835158110947901e-08);    dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.7724095125560946811081322985e-08);    dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.4614432955971132569968860233e-08);    dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.2471794980050867512294061891e-08);    dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.1523798290458784610230199344e-08);    dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.2064832489437534542041040184e-08);    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.04477169029350256435316644493e-07);   dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.19250280944620257443805710485e-07);   dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.36966982725588978654041029615e-07);   dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.58130247846381041027699152436e-07);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.82377384812654863038691147988e-07);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.05583778245412633433934301948e-07);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.10326379301853336795686477738e-07);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.37482206060161206336523452036e-07);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.88755584306424047416914864854e-07);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.2265357766449574306882693267e-06);    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.9739852013143676487867902026e-06);    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000100004176278235088881096950105);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0000199073838489821681991178018081);  dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000273413090343147765148014327150);  dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.4470843942344237748899879940e-06);    dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00007098969970347674307623044850);    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00016704539863875736769812786067);    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00002819398055929628850294406363);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00036558603837525275836608884064);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.00017982561472134418587634980117); /* j=0  */
}

/* A3_gt1: order=30, x = 11/(5z)-1, range z∈[1.1,∞); caller multiplies result by 1/z^6 */
DEVICE_FUNC slc_type slc_olver_cheb_A3_gt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.0069285750787303634897997963e-18);    dd = tmp; /* j=30 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.4806598977677176106283840244e-17);    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.2384771938569255638904297651e-17);    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.5115651805888443184822853595e-16);    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.6896565961641739017452636964e-15);    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.0593669930916099079755351563e-15);    dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.8084101506541792942694560802e-14);    dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.7816961527997797696251868875e-13);    dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.2460237635733980528416501227e-13);    dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.7723525020626230919721640081e-12);    dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.7042296334409430377389900278e-11);    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.5950686572918996453336138108e-11);    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.3350445956255561668232014995e-10);    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.4409346199138658887871461320e-09);    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.1161715053791743082427422443e-09);    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.5457982304266541145999235022e-08);    dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.0369725993417659101913919101e-07);    dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.1232986512903717525448312012e-07);    dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.5958781571808992162953719817e-06);    dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.9914810727868915476543145465e-06);    dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00002172917966339623434407978263);    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00007574004596069392921153301833);    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00025214920745855079895784825637);    dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00079545702851302155411892534965);    dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00235408261133449663958121821593);    dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0064497878252851092073278056238);     dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0160738524035979408472979609051);     dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.035563362418888483652711005520);      dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.067500816575851826744877535903);      dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.104636462534700704670877382304);      dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.123783199829515294670493131190);   /* j=0  */
}

/* A4_lt1: order=29, x = 5*z/2-1, range z∈[0,0.8) */
DEVICE_FUNC slc_type slc_olver_cheb_A4_lt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.3309428552190587304662883477e-08);    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.5923752117132254429002796600e-08);    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.8685739487689556252374879267e-08);    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.1616557064701510611273692060e-08);    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.4740302885185237434662649907e-08);    dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.8084701352766049815367147717e-08);    dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.1682117173547642845382848197e-08);    dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.5571368194694340198117635845e-08);    dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.9802057381568863702541294988e-08);    dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.4447762662767276209052293773e-08);    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.9651053193022652369837650411e-08);    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.5780431507637165113885884236e-08);    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.3964150324206644900787216386e-08);    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.7819524319114212999768013738e-08);    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.18689501178886741400633921047e-07);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.00132031535793489976535190025e-07);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.23224678096490060264249970540e-07);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.00664292214481531598338960828e-06);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.38418218951722002658891397905e-06);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.1401128250377780476084336340e-06);    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.2263039911196207101468331210e-06);    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0000114788756505519986352882940648);  dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.88212148790135672249935711657e-06);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00007976881782603940889444573924);    dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00004514948935538730085479280454);    dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00015490809725932037720034762889);    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00019737453734363989127226073272);    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00033066000498098017589672988293);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00033066000498098017589672988293);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.00009054703770051610946958226736);  /* j=0  */
}

/* A4_gt1: order=17 (GSL truncates at 18 of 30 available terms), x = 12/(5z)-1, range z∈[1.2,∞); caller multiplies result by 1/z^8 */
DEVICE_FUNC slc_type slc_olver_cheb_A4_gt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.4493369492600677068285936533e-08);    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.2030895484325645640823940625e-07);    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.6981575241150758412492331833e-07);    dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.3457656998119148699124716204e-06);    dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.000012503722965474638015488600967);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.000045254366680989687988902825193);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00015802027574996477115667974856);    dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00052995667873006847211519193478);    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00169783446445524322560925166335);    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.005162114514159370516947823271);      dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.014775225692561697963781115014);      dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.039413982058824310099856035361);      dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.096751915348145944032096342479);      dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.215024488759339557817435404261);      dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.42359963977172689685150061355);       dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.71964022270555684403652781941);       dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.01812701728669338904729927846);       dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(1.15309329391198493586724229008);     /* j=0  */
}

/* B2_lt1: order=39, x = 5*z/2-1, range z∈[0,0.8); caller divides result by z */
DEVICE_FUNC slc_type slc_olver_cheb_B2_lt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.4068313177952244040559740439e-11);    dd = tmp; /* j=39 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.8663910168392483929411418190e-11);    dd = tmp; /* j=38 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.0433101857132782485813325981e-10);    dd = tmp; /* j=37 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.4164870008713668767293008546e-10);    dd = tmp; /* j=36 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.8125071664276678046551271701e-10);    dd = tmp; /* j=35 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.2384857772457918539228234321e-10);    dd = tmp; /* j=34 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.7025926680620777594992221143e-10);    dd = tmp; /* j=33 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.2143959338863177145307610452e-10);    dd = tmp; /* j=32 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.7852978599966867611179315200e-10);    dd = tmp; /* j=31 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.4290993195074905891788459756e-10);    dd = tmp; /* j=30 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.1627434258513453901420776514e-10);    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.0073113636087448745018831981e-10);    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.9893770813548773664326279169e-10);    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.1428799553234876296804561100e-10);    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.5117576805266622854647303110e-10);    dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.1153716777215047842790244968e-09);    dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.3145743937732330609242633070e-09);    dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.5592350940805373500866440401e-09);    dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.8638240716608748862087923337e-09);    dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.2488361522108255229193038962e-09);    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.7440714072221673882163135170e-09);    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.3941665009266174865683284781e-09);    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.2680446690508456935030086136e-09);    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.4744009217215145730697754561e-09);    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.1818502280703532276832887290e-09);    dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 9.6169275086179165484403221944e-09);    dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.28932576330421806740136816643e-08);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.60642096463700438411396889489e-08);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.33191430762944336526965187651e-08);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.83377228267274327911131293091e-08);   dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.49603056041381416881299945557e-07);   dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.38879444715436544130673956170e-07);   dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.33129571185610681090725934031e-06);   dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.79055017080406086541563835433e-06);   dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.35593745904151401624656805567e-06);   dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00001961398056848881816694014889);    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00003390879948656432545900779710);    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00008251723219239754024210552679);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00033803599647571227535304316937);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.00073681565841337130021924199490);  /* j=0  */
}

/* B2_gt1: order=39, x = 12/(5z)-1, range z∈(1.2,∞); caller multiplies result by 1/z^3 */
DEVICE_FUNC slc_type slc_olver_cheb_B2_gt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.3666534694476306077416831958e-11);    dd = tmp; /* j=39 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.8124980266864320351456993068e-11);    dd = tmp; /* j=38 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.4211345443901713467637018423e-11);    dd = tmp; /* j=37 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.0285354732538663013167579792e-10);    dd = tmp; /* j=36 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.3512709089611470626617830434e-10);    dd = tmp; /* j=35 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.7232373309560278402012124481e-10);    dd = tmp; /* j=34 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.1603988122184568375561077873e-10);    dd = tmp; /* j=33 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.6829406619847450633596163305e-10);    dd = tmp; /* j=32 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.3168684677374908553161911299e-10);    dd = tmp; /* j=31 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.0962270881243451160378710952e-10);    dd = tmp; /* j=30 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.0662318868755257959686944117e-10);    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.2877567918342950225937136855e-10);    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.8438674499372126663957464312e-10);    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.8494846881180588507969988989e-10);    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.2465923213464381457319481498e-09);    dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.5923172019517426277886522758e-09);    dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.0554738667134200145781857289e-09);    dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.6853389444008414186916562103e-09);    dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.5562625457426178152760148639e-09);    dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.7831253582139967461241674569e-09);    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.5483472971925614347299375295e-09);    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.1509111940885962831104149355e-09);    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.3099107013728717842406906896e-08);    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.9293230611988282919101954538e-08);    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.9396476233013923711978522963e-08);    dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.6589706973010511603890144294e-08);    dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.7019669092537400811434860763e-08);    dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.3202687370822203731489855050e-07);    dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.2887828521334625189639122509e-07);    dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.7644120964426705960749504975e-07);    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.9259859656183110299492296029e-07);    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.9003813640537799587086928278e-08);    dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.4832533969517775991951008218e-06);    dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00001125979647123875721949743970);    dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00003037629997093072196779489677);    dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00004493525295901613184489898748);    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00002812066284012343531484682886);    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00030411304425639768103075864567);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00034820459990648274622193981840);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(0.00118587147272683864479328868589);  /* j=0  */
}

/* B3_lt1: order=39, x = 5*z/2-1, range z∈[0,0.8) */
DEVICE_FUNC slc_type slc_olver_cheb_B3_lt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.5049645660259882970547555831e-08);    dd = tmp; /* j=39 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.0226342286491286957075289622e-08);    dd = tmp; /* j=38 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-7.5658969771439627809239950461e-08);    dd = tmp; /* j=37 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.0148011725394892565174207341e-07);    dd = tmp; /* j=36 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.2782806851555809369226440495e-07);    dd = tmp; /* j=35 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.5484895085808513749026173074e-07);    dd = tmp; /* j=34 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.8269911328756771201465223313e-07);    dd = tmp; /* j=33 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.1154781038298751985689113868e-07);    dd = tmp; /* j=32 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.4158028250762304756044254231e-07);    dd = tmp; /* j=31 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.7300134179365690589640458993e-07);    dd = tmp; /* j=30 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.0603959751354749520615015472e-07);    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.4095248501364300041684648230e-07);    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.7803230006989446874174476515e-07);    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.1761348515688145911438168306e-07);    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.6008146297767601862670079590e-07);    dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 5.0588335673197236002812826526e-07);    dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.5554095284507959561958605420e-07);    dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.0966619703735610352576581485e-07);    dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-6.6897926072697370325310483359e-07);    dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.3432860378667354971042255937e-07);    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.0671146292125665050876015280e-07);    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 8.8729318903693324226127054792e-07);    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.7743335011819134006676476250e-07);    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.07878303863211630544654040875e-06);   dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.19376077392564467408373553343e-06);   dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.32759146107893129050610165582e-06);   dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.49581306041395051804547535093e-06);   dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.74816651036678291794777245325e-06);   dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.23292405803003860894449897815e-06);   dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 3.3322423743855900506302033234e-06);    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.8220577442406209989680801335e-06);    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00001061765189536459018739585094);    dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00001668672297078590514293325326);    dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00001528986060172183690742576230);    dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00001416880012891046449980449746);    dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00007488354272621512385016593760);    dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00005229657281480196749313930265);    dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00024762975547895881652073467771);    dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00025474937951101049982680561302);    dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.00137160820526992057354001614451); /* j=0  */
}

/* B3_gt1: order=29, x = 12/(5z)-1, range z∈[1.2,∞); caller multiplies result by 1/z^6 */
DEVICE_FUNC slc_type slc_olver_cheb_B3_gt1(slc_type x) {
    slc_type d = SLC_TYPE(0.0), dd = SLC_TYPE(0.0), tmp;
    slc_type y2 = SLC_TYPE(2.0) * x;
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.0354151158738819867477996807e-07);    dd = tmp; /* j=29 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-4.1358791499961929237755474814e-07);    dd = tmp; /* j=28 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 6.3705856964426840441434605593e-07);    dd = tmp; /* j=27 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-8.8174688524627071175315084910e-07);    dd = tmp; /* j=26 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.15687781098593231076084710267e-06);   dd = tmp; /* j=25 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-1.47383331248116454652025598620e-06);   dd = tmp; /* j=24 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 1.84714740375289956396370322228e-06);   dd = tmp; /* j=23 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-2.29592697828824392391071619788e-06);   dd = tmp; /* j=22 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 2.84594975572077091520522824686e-06);   dd = tmp; /* j=21 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-3.5328595506791663127928952625e-06);    dd = tmp; /* j=20 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 4.4071884714230296614449244106e-06);    dd = tmp; /* j=19 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-5.5425216624642184684300615394e-06);    dd = tmp; /* j=18 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 7.0492613694235423068926562567e-06);    dd = tmp; /* j=17 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-9.0986920398931223804111374679e-06);    dd = tmp; /* j=16 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00001196634424990735214466633513);    dd = tmp; /* j=15 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00001611102197712439539300336438);    dd = tmp; /* j=14 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00002231453668447775219665947479);    dd = tmp; /* j=13 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00003190003869717837686356945696);    dd = tmp; /* j=12 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00004694886396757430431607955146);    dd = tmp; /* j=11 */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.00007000275849659556221916572733);    dd = tmp; /* j=10 */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.00010136264202696513867821487205);    dd = tmp; /* j=9  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0001288293344663774273453147788);     dd = tmp; /* j=8  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0001000944653368032985720548637);     dd = tmp; /* j=7  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0001281773889155631494321316520);     dd = tmp; /* j=6  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0008219952303590803584426516821);     dd = tmp; /* j=5  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0021878564157692275944613452462);     dd = tmp; /* j=4  */
    tmp = d; d = y2*d - dd + SLC_TYPE(-0.0036187389410353156728771706336);     dd = tmp; /* j=3  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0026154252498599303282569321117);     dd = tmp; /* j=2  */
    tmp = d; d = y2*d - dd + SLC_TYPE( 0.0036618484329295342954730801917);     dd = tmp; /* j=1  */
    return x * d - dd + SLC_TYPE(0.5) * SLC_TYPE(-0.0102445379362695740863663926486);  /* j=0  */
}

/* --- Olver coefficient functions --- */

/* A1(z, abs_zeta): first-order correction to Asum; returns (val, err) */
DEVICE_FUNC slc_result slc_olver_A1(slc_type z, slc_type abs_zeta) {
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_type val, err;
    if (z < SLC_TYPE(0.98)) {
        slc_type t  = SLC_TYPE(1.0) / sqrt(SLC_TYPE(1.0) - z*z);
        slc_type rz = sqrt(abs_zeta);
        slc_type t2 = t*t;
        slc_type term1 =  t2*(SLC_TYPE(81.0) - SLC_TYPE(462.0)*t2 + SLC_TYPE(385.0)*t2*t2)/SLC_TYPE(1152.0);
        slc_type term2 = -SLC_TYPE(455.0)/(SLC_TYPE(4608.0)*abs_zeta*abs_zeta*abs_zeta);
        slc_type term3 =  SLC_TYPE(7.0)*t*(-SLC_TYPE(3.0) + SLC_TYPE(5.0)*t2)/(SLC_TYPE(1152.0)*rz*rz*rz);
        err = SLC_TYPE(2.0) * eps_mach * (FABS(term1) + FABS(term2) + FABS(term3));
        val = term1 + term2 + term3;
    } else if (z < SLC_TYPE(1.02)) {
        slc_type a  = SLC_TYPE(1.0) - z;
        val = SLC_TYPE(-0.00444444444444444444444444444444)
             +a*(SLC_TYPE(-0.00184415584415584415584415584416)
             +a*(SLC_TYPE( 0.00056812076812076812076812076812)
             +a*(SLC_TYPE( 0.00168137865661675185484709294233)
             +a*(SLC_TYPE( 0.00186744042139000122193399504324)
             +a*(SLC_TYPE( 0.00161330105833747826430066790326)
             +a*(SLC_TYPE( 0.00123177312220625816558607537838)
             +a*(SLC_TYPE( 0.00087334711007377573881689318421)
             +a*(SLC_TYPE( 0.00059004942455353250141217015410)))))))));
        err = SLC_TYPE(2.0) * eps_mach * FABS(val);
    } else {
        slc_type t  = SLC_TYPE(1.0) / (z * sqrt(SLC_TYPE(1.0) - SLC_TYPE(1.0)/(z*z)));
        slc_type rz = sqrt(abs_zeta);
        slc_type t2 = t*t;
        slc_type term1 = -t2*(SLC_TYPE(81.0) + SLC_TYPE(462.0)*t2 + SLC_TYPE(385.0)*t2*t2)/SLC_TYPE(1152.0);
        slc_type term2 =  SLC_TYPE(455.0)/(SLC_TYPE(4608.0)*abs_zeta*abs_zeta*abs_zeta);
        slc_type term3 = -SLC_TYPE(7.0)*t*(SLC_TYPE(3.0) + SLC_TYPE(5.0)*t2)/(SLC_TYPE(1152.0)*rz*rz*rz);
        err = SLC_TYPE(2.0) * eps_mach * (FABS(term1) + FABS(term2) + FABS(term3));
        val = term1 + term2 + term3;
    }
    return SLC_RESULT(val, err);
}

/* A2(z, abs_zeta): second-order correction to Asum */
DEVICE_FUNC slc_type slc_olver_A2(slc_type z, slc_type abs_zeta) {
    if (z < SLC_TYPE(0.88)) {
        slc_type t  = SLC_TYPE(1.0) / sqrt(SLC_TYPE(1.0) - z*z);
        slc_type t2 = t*t;
        slc_type t4 = t2*t2;
        slc_type t6 = t4*t2;
        slc_type t8 = t4*t4;
        slc_type rz  = sqrt(abs_zeta);
        slc_type z3  = abs_zeta*abs_zeta*abs_zeta;
        slc_type z32 = rz*rz*rz;
        slc_type z92 = z3*z32;
        slc_type term1 = t4*(SLC_TYPE(4465125.0) - SLC_TYPE(94121676.0)*t2 + SLC_TYPE(349922430.0)*t4 - SLC_TYPE(446185740.0)*t6 + SLC_TYPE(185910725.0)*t8)/SLC_TYPE(39813120.0);
        slc_type term2 = -SLC_TYPE(40415375.0)/(SLC_TYPE(127401984.0)*z3*z3);
        slc_type term3 = -SLC_TYPE(95095.0)/SLC_TYPE(15925248.0)*t*(SLC_TYPE(3.0) - SLC_TYPE(5.0)*t2)/z92;
        slc_type term4 = -SLC_TYPE(455.0)/SLC_TYPE(5308416.0)*t2*(SLC_TYPE(81.0) - SLC_TYPE(462.0)*t2 + SLC_TYPE(385.0)*t4)/z3;
        slc_type term5 = -SLC_TYPE(7.0)/SLC_TYPE(19906560.0)*t*t2*(SLC_TYPE(30375.0) - SLC_TYPE(369603.0)*t2 + SLC_TYPE(765765.0)*t4 - SLC_TYPE(425425.0)*t6)/z32;
        return term1 + term2 + term3 + term4 + term5;
    } else if (z < SLC_TYPE(1.12)) {
        slc_type a = SLC_TYPE(1.0) - z;
        return SLC_TYPE( 0.000693735541354588973636592684210)
              +a*(SLC_TYPE( 0.000464483490365843307019777608010)
              +a*(SLC_TYPE(-0.000289036254605598132482570468291)
              +a*(SLC_TYPE(-0.000874764943953712638574497548110)
              +a*(SLC_TYPE(-0.001029716376139865629968584679350)
              +a*(SLC_TYPE(-0.000836857329713810600584714031650)
              +a*(SLC_TYPE(-0.000488910893527218954998270124540)
              +a*(SLC_TYPE(-0.000144236747940817220502256810151)
              +a*(SLC_TYPE( 0.000114363800986163478038576460325)
              +a*(SLC_TYPE( 0.000266806881492777536223944807117)
              +a*(SLC_TYPE(-0.011975517576151069627471048587000)))))))))));
    } else {
        slc_type t  = SLC_TYPE(1.0) / (z * sqrt(SLC_TYPE(1.0) - SLC_TYPE(1.0)/(z*z)));
        slc_type t2 = t*t;
        slc_type t4 = t2*t2;
        slc_type t6 = t4*t2;
        slc_type t8 = t4*t4;
        slc_type rz  = sqrt(abs_zeta);
        slc_type z3  = abs_zeta*abs_zeta*abs_zeta;
        slc_type z32 = rz*rz*rz;
        slc_type z92 = z3*z32;
        slc_type term1 = t4*(SLC_TYPE(4465125.0) + SLC_TYPE(94121676.0)*t2 + SLC_TYPE(349922430.0)*t4 + SLC_TYPE(446185740.0)*t6 + SLC_TYPE(185910725.0)*t8)/SLC_TYPE(39813120.0);
        slc_type term2 = -SLC_TYPE(40415375.0)/(SLC_TYPE(127401984.0)*z3*z3);
        slc_type term3 =  SLC_TYPE(95095.0)/SLC_TYPE(15925248.0)*t*(SLC_TYPE(3.0) + SLC_TYPE(5.0)*t2)/z92;
        slc_type term4 = -SLC_TYPE(455.0)/SLC_TYPE(5308416.0)*t2*(SLC_TYPE(81.0) + SLC_TYPE(462.0)*t2 + SLC_TYPE(385.0)*t4)/z3;
        slc_type term5 =  SLC_TYPE(7.0)/SLC_TYPE(19906560.0)*t*t2*(SLC_TYPE(30375.0) + SLC_TYPE(369603.0)*t2 + SLC_TYPE(765765.0)*t4 + SLC_TYPE(425425.0)*t6)/z32;
        return term1 + term2 + term3 + term4 + term5;
    }
}

/* A3(z): third-order correction to Asum (uses Chebyshev outside near-z=1) */
DEVICE_FUNC slc_type slc_olver_A3(slc_type z) {
    if (z < SLC_TYPE(0.9)) {
        slc_type x = SLC_TYPE(20.0)*z/SLC_TYPE(9.0) - SLC_TYPE(1.0);
        return slc_olver_cheb_A3_lt1(x);
    } else if (z < SLC_TYPE(1.1)) {
        slc_type a = SLC_TYPE(1.0) - z;
        return SLC_TYPE(-0.000354211971457743840771125759200)
              +a*(SLC_TYPE(-0.000312322527890318832782774881353)
              +a*(SLC_TYPE( 0.000277947465383133980329617631915)
              +a*(SLC_TYPE( 0.000919803044747966977054155192400)
              +a*(SLC_TYPE( 0.001147600388275977640983696906320)
              +a*(SLC_TYPE( 0.000869239326123625742931772044544)
              +a*(SLC_TYPE( 0.000287392257282507334785281718027)))))));
    } else {
        slc_type x   = SLC_TYPE(11.0)/(SLC_TYPE(5.0)*z) - SLC_TYPE(1.0);
        slc_type zi2 = SLC_TYPE(1.0)/(z*z);
        return slc_olver_cheb_A3_gt1(x) * zi2*zi2*zi2;
    }
}

/* A4(z): fourth-order correction to Asum (uses Chebyshev outside near-z=1) */
DEVICE_FUNC slc_type slc_olver_A4(slc_type z) {
    if (z < SLC_TYPE(0.8)) {
        slc_type x = SLC_TYPE(5.0)*z/SLC_TYPE(2.0) - SLC_TYPE(1.0);
        return slc_olver_cheb_A4_lt1(x);
    } else if (z < SLC_TYPE(1.2)) {
        slc_type a = SLC_TYPE(1.0) - z;
        return SLC_TYPE( 0.00037819419920177291402661228437)
              +a*(SLC_TYPE( 0.00040494390552363233477213857527)
              +a*(SLC_TYPE(-0.00045764735528936113047289344569)
              +a*(SLC_TYPE(-0.00165361044229650225813161341879)
              +a*(SLC_TYPE(-0.00217527517983360049717137015539)
              +a*(SLC_TYPE(-0.00152003287866490735107772795537))))));
    } else {
        slc_type x   = SLC_TYPE(12.0)/(SLC_TYPE(5.0)*z) - SLC_TYPE(1.0);
        slc_type zi2 = SLC_TYPE(1.0)/(z*z);
        /* GSL A4_gt1 uses order=17 (18 terms), not the full 30-element table */
        return slc_olver_cheb_A4_gt1(x) * zi2*zi2*zi2*zi2;
    }
}

/* B0(z, abs_zeta): zeroth-order Bsum coefficient */
DEVICE_FUNC slc_type slc_olver_B0(slc_type z, slc_type abs_zeta) {
    if (z < SLC_TYPE(0.98)) {
        slc_type t = SLC_TYPE(1.0) / sqrt(SLC_TYPE(1.0) - z*z);
        return -SLC_TYPE(5.0)/(SLC_TYPE(48.0)*abs_zeta*abs_zeta)
               + t*(-SLC_TYPE(3.0) + SLC_TYPE(5.0)*t*t)/(SLC_TYPE(24.0)*sqrt(abs_zeta));
    } else if (z < SLC_TYPE(1.02)) {
        slc_type a = SLC_TYPE(1.0) - z;
        return SLC_TYPE( 0.0179988721413553309252458658183)
              +a*(SLC_TYPE( 0.0111992982212877614645974276203)
              +a*(SLC_TYPE( 0.0059404069786014304317781160605)
              +a*(SLC_TYPE( 0.0028676724516390040844556450173)
              +a*(SLC_TYPE( 0.0012339189052567271708525111185)
              +a*(SLC_TYPE( 0.0004169250674535178764734660248)
              +a*(SLC_TYPE( 0.0000330173385085949806952777365)
              +a*(SLC_TYPE(-0.0001318076238578203009990106425)
              +a*(SLC_TYPE(-0.0001906870370050847239813945647)))))))));
    } else {
        slc_type t = SLC_TYPE(1.0) / (z * sqrt(SLC_TYPE(1.0) - SLC_TYPE(1.0)/(z*z)));
        return -SLC_TYPE(5.0)/(SLC_TYPE(48.0)*abs_zeta*abs_zeta)
               + t*(SLC_TYPE(3.0) + SLC_TYPE(5.0)*t*t)/(SLC_TYPE(24.0)*sqrt(abs_zeta));
    }
}

/* B1(z, abs_zeta): first-order Bsum correction */
DEVICE_FUNC slc_type slc_olver_B1(slc_type z, slc_type abs_zeta) {
    if (z < SLC_TYPE(0.88)) {
        slc_type t  = SLC_TYPE(1.0) / sqrt(SLC_TYPE(1.0) - z*z);
        slc_type t2 = t*t;
        slc_type rz  = sqrt(abs_zeta);
        slc_type z32 = rz*rz*rz;
        slc_type z92 = z32*z32*z32;
        slc_type term1 = t*t*t*(SLC_TYPE(30375.0) - SLC_TYPE(369603.0)*t2 + SLC_TYPE(765765.0)*t2*t2 - SLC_TYPE(425425.0)*t2*t2*t2)/SLC_TYPE(414720.0);
        slc_type term2 = SLC_TYPE(85085.0)/(SLC_TYPE(663552.0)*z92);
        slc_type term3 = SLC_TYPE(385.0)/SLC_TYPE(110592.0)*t*(SLC_TYPE(3.0) - SLC_TYPE(5.0)*t2)/(abs_zeta*abs_zeta*abs_zeta);
        slc_type term4 = SLC_TYPE(5.0)/SLC_TYPE(55296.0)*t2*(SLC_TYPE(81.0) - SLC_TYPE(462.0)*t2 + SLC_TYPE(385.0)*t2*t2)/z32;
        return -(term1 + term2 + term3 + term4)/rz;
    } else if (z < SLC_TYPE(1.12)) {
        slc_type a = SLC_TYPE(1.0) - z;
        return SLC_TYPE(-0.00149282953213429172050073403334)
              +a*(SLC_TYPE(-0.00175640941909277865678308358128)
              +a*(SLC_TYPE(-0.00113346148874174912576929663517)
              +a*(SLC_TYPE(-0.00034691090981382974689396961817)
              +a*(SLC_TYPE( 0.00022752516104839243675693256916)
              +a*(SLC_TYPE( 0.00051764145724244846447294636552)
              +a*(SLC_TYPE( 0.00058906174858194233998714243010)
              +a*(SLC_TYPE( 0.00053485514521888073087240392846)
              +a*(SLC_TYPE( 0.00042891792986220150647633418796)
              +a*(SLC_TYPE( 0.00031639765900613633260381972850)
              +a*(SLC_TYPE( 0.00021908147678699592975840749194)))))))))));
    } else {
        slc_type t  = SLC_TYPE(1.0) / (z * sqrt(SLC_TYPE(1.0) - SLC_TYPE(1.0)/(z*z)));
        slc_type t2 = t*t;
        slc_type rz  = sqrt(abs_zeta);
        slc_type z32 = rz*rz*rz;
        slc_type z92 = z32*z32*z32;
        slc_type term1 = -t2*t*(SLC_TYPE(30375.0) + SLC_TYPE(369603.0)*t2 + SLC_TYPE(765765.0)*t2*t2 + SLC_TYPE(425425.0)*t2*t2*t2)/SLC_TYPE(414720.0);
        slc_type term2 = SLC_TYPE(85085.0)/(SLC_TYPE(663552.0)*z92);
        slc_type term3 = -SLC_TYPE(385.0)/SLC_TYPE(110592.0)*t*(SLC_TYPE(3.0) + SLC_TYPE(5.0)*t2)/(abs_zeta*abs_zeta*abs_zeta);
        slc_type term4 = SLC_TYPE(5.0)/SLC_TYPE(55296.0)*t2*(SLC_TYPE(81.0) + SLC_TYPE(462.0)*t2 + SLC_TYPE(385.0)*t2*t2)/z32;
        return (term1 + term2 + term3 + term4)/rz;
    }
}

/* B2(z): second-order Bsum correction (uses Chebyshev outside near-z=1) */
DEVICE_FUNC slc_type slc_olver_B2(slc_type z) {
    if (z < SLC_TYPE(0.8)) {
        slc_type x = SLC_TYPE(5.0)*z/SLC_TYPE(2.0) - SLC_TYPE(1.0);
        return slc_olver_cheb_B2_lt1(x) / z;
    } else if (z <= SLC_TYPE(1.2)) {
        slc_type a = SLC_TYPE(1.0) - z;
        return SLC_TYPE( 0.00055221307672129279005986982501)
              +a*(SLC_TYPE( 0.00089586516310476929281129228969)
              +a*(SLC_TYPE( 0.00067015003441569770883539158863)
              +a*(SLC_TYPE( 0.00010166263361949045682945811828)
              +a*(SLC_TYPE(-0.00044086345133806887291336488582)
              +a*(SLC_TYPE(-0.00073963081508788743392883072523)
              +a*(SLC_TYPE(-0.00076745494377839561259903887331)
              +a*(SLC_TYPE(-0.00060829038106040362291568012663)
              +a*(SLC_TYPE(-0.00037128707528893496121336168683)
              +a*(SLC_TYPE(-0.00014116325105702609866850307176))))))))));
    } else {
        slc_type zi = SLC_TYPE(1.0)/z;
        slc_type x  = SLC_TYPE(12.0)/SLC_TYPE(5.0) * zi - SLC_TYPE(1.0);
        return slc_olver_cheb_B2_gt1(x) * zi*zi*zi;
    }
}

/* B3(z): third-order Bsum correction (uses Chebyshev outside near-z=1) */
DEVICE_FUNC slc_type slc_olver_B3(slc_type z) {
    if (z < SLC_TYPE(0.8)) {
        slc_type x = SLC_TYPE(5.0)*z/SLC_TYPE(2.0) - SLC_TYPE(1.0);
        return slc_olver_cheb_B3_lt1(x);
    } else if (z < SLC_TYPE(1.2)) {
        slc_type a = SLC_TYPE(1.0) - z;
        return SLC_TYPE(-0.00047461779655995980754441833105)
              +a*(SLC_TYPE(-0.00095572913429464297452176811898)
              +a*(SLC_TYPE(-0.00080369634512082892655558133973)
              +a*(SLC_TYPE(-0.00000727921669154784138080600339)
              +a*(SLC_TYPE( 0.00093162500331581345235746518994)
              +a*(SLC_TYPE( 0.00149848796913751497227188612403)
              +a*(SLC_TYPE( 0.00148406039675949727870390426462)))))));
    } else {
        slc_type x   = SLC_TYPE(12.0)/(SLC_TYPE(5.0)*z) - SLC_TYPE(1.0);
        slc_type zi2 = SLC_TYPE(1.0)/(z*z);
        return slc_olver_cheb_B3_gt1(x) * zi2*zi2*zi2;
    }
}

/* Asum: 1 + A1/ν² + A2/ν⁴ + A3/ν⁶ + A4/ν⁸; returns (val, err) */
DEVICE_FUNC slc_result slc_olver_Asum(slc_type nu, slc_type z, slc_type abs_zeta) {
#ifdef SLC_DOUBLE
    const slc_type eps_mach = SLC_TYPE(SLC_DBL_EPSILON);
#else
    const slc_type eps_mach = SLC_TYPE(SLC_FLT_EPSILON);
#endif
    slc_type nu2   = nu * nu;
    slc_result A1r = slc_olver_A1(z, abs_zeta);
    slc_type   A2  = slc_olver_A2(z, abs_zeta);
    slc_type   A3  = slc_olver_A3(z);
    slc_type   A4  = slc_olver_A4(z);
    slc_type err   = A1r.y / nu2 + eps_mach;
    slc_type val   = SLC_TYPE(1.0) + A1r.x/nu2 + A2/(nu2*nu2) + A3/(nu2*nu2*nu2) + A4/(nu2*nu2*nu2*nu2);
    return SLC_RESULT(val, err);
}

/* Bsum: B0 + B1/ν² + B2/ν⁴ + B3/ν⁸ (note: GSL uses ν⁸ not ν⁶ for B3) */
DEVICE_FUNC slc_type slc_olver_Bsum(slc_type nu, slc_type z, slc_type abs_zeta) {
    slc_type nu2 = nu * nu;
    slc_type B0  = slc_olver_B0(z, abs_zeta);
    slc_type B1  = slc_olver_B1(z, abs_zeta);
    slc_type B2  = slc_olver_B2(z);
    slc_type B3  = slc_olver_B3(z);
    return B0 + B1/nu2 + B2/(nu2*nu2) + B3/(nu2*nu2*nu2*nu2);
}

#endif /* _SLC_SPECFUNC_BESSEL_OLVER_INC_ */
