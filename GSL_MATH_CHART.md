# GSL Math Function Reference Chart

Groups are ordered from simplest average parameter signature to most complex.
Within each group, functions are ordered from simplest to most complex parameters.

**Parameter notation shorthand**

| Symbol | Type |
|--------|------|
| `z` | `gsl_complex` (two doubles: real + imaginary) |
| `x y r` | `double` scalar |
| `n m l` | `int` / `unsigned int` |
| `s` | `unsigned int` (index/count) |
| `arr[]` | `double[]` output array |
| `v` | `gsl_vector*` |
| `M` | `gsl_matrix*` |
| `P` | `gsl_permutation*` |
| `tau` | `gsl_vector*` (Householder scalars) |
| `mode` | `gsl_mode_t` (precision flag) |

**Impl** column:

| Symbol | Meaning |
|--------|---------|
| `S` | Implemented in GLSL shader (`shaders/libSLC/`) |
| `C` | Implemented in C++ |
| `✓` | Passed testing |

**GPU Equiv** column: indicates a direct built-in equivalent exists in the given language (no implementation needed).

| Symbol | Language |
|--------|----------|
| `G` | GLSL |
| `H` | HLSL |
| `C` | OpenCL |

---

## 1. Complex Numbers (`gsl_complex_*`)

All inputs are `gsl_complex` (re, im pair) unless noted. Sorted: properties → unary → binary (z,z) → mixed (z,x) → elementary → trig → hyperbolic → inverse trig → inverse hyperbolic → array operations.

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_complex_rect` | `double x, double y` | `z` | Construct z = x + iy | [complex/gsl_complex_math.h:41](reference/gsl/complex/gsl_complex_math.h) | | |
| `gsl_complex_polar` | `double r, double theta` | `z` | Construct z = r·e^(iθ) | [complex/gsl_complex_math.h:39](reference/gsl/complex/gsl_complex_math.h) | | |
| `gsl_complex_abs` | `gsl_complex z` | `double` | \|z\| = sqrt(re²+im²) via hypot | [complex/gsl_complex_math.h:60](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_abs2` | `gsl_complex z` | `double` | \|z\|² = re²+im² | [complex/gsl_complex_math.h:61](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arg` | `gsl_complex z` | `double` | arg(z) = atan2(im, re), range (−π, π] | [complex/gsl_complex_math.h:59](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_logabs` | `gsl_complex z` | `double` | log\|z\|, stable for large z | [complex/gsl_complex_math.h:62](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_negative` | `gsl_complex z` | `z` | −z | [complex/gsl_complex_math.h:83](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_conjugate` | `gsl_complex z` | `z` | conj(z) = re − i·im | [complex/gsl_complex_math.h:81](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_inverse` | `gsl_complex z` | `z` | 1/z = conj(z)/\|z\|² | [complex/gsl_complex_math.h:82](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sqrt` | `gsl_complex z` | `z` | √z, branch cut on negative real axis | [complex/gsl_complex_math.h:87](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_exp` | `gsl_complex z` | `z` | e^z = e^re · (cos(im) + i·sin(im)) | [complex/gsl_complex_math.h:93](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_log` | `gsl_complex z` | `z` | log(z) = log\|z\| + i·arg(z) | [complex/gsl_complex_math.h:94](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_log10` | `gsl_complex z` | `z` | log₁₀(z) = log(z)/log(10) | [complex/gsl_complex_math.h:95](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sin` | `gsl_complex z` | `z` | sin(z) = sin(re)cosh(im) + i·cos(re)sinh(im) | [complex/gsl_complex_math.h:100](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_cos` | `gsl_complex z` | `z` | cos(z) = cos(re)cosh(im) − i·sin(re)sinh(im) | [complex/gsl_complex_math.h:101](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_tan` | `gsl_complex z` | `z` | tan(z) = sin(z)/cos(z), overflow-safe | [complex/gsl_complex_math.h:104](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sec` | `gsl_complex z` | `z` | 1/cos(z) | [complex/gsl_complex_math.h:102](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_csc` | `gsl_complex z` | `z` | 1/sin(z) | [complex/gsl_complex_math.h:103](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_cot` | `gsl_complex z` | `z` | cos(z)/sin(z) | [complex/gsl_complex_math.h:105](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arcsin` | `gsl_complex z` | `z` | arcsin(z) = −i·log(iz + √(1−z²)) | [complex/gsl_complex_math.h:109](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccos` | `gsl_complex z` | `z` | arccos(z) = −i·log(z + i√(1−z²)) | [complex/gsl_complex_math.h:111](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arctan` | `gsl_complex z` | `z` | arctan(z) = (i/2)·log((1−iz)/(1+iz)) | [complex/gsl_complex_math.h:117](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arcsec` | `gsl_complex z` | `z` | arccos(1/z) | [complex/gsl_complex_math.h:113](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccsc` | `gsl_complex z` | `z` | arcsin(1/z) | [complex/gsl_complex_math.h:115](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccot` | `gsl_complex z` | `z` | arctan(1/z) | [complex/gsl_complex_math.h:118](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sinh` | `gsl_complex z` | `z` | sinh(z) = sinh(re)cos(im) + i·cosh(re)sin(im) | [complex/gsl_complex_math.h:122](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_cosh` | `gsl_complex z` | `z` | cosh(z) = cosh(re)cos(im) + i·sinh(re)sin(im) | [complex/gsl_complex_math.h:123](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_tanh` | `gsl_complex z` | `z` | sinh(z)/cosh(z) | [complex/gsl_complex_math.h:126](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sech` | `gsl_complex z` | `z` | 1/cosh(z) | [complex/gsl_complex_math.h:124](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_csch` | `gsl_complex z` | `z` | 1/sinh(z) | [complex/gsl_complex_math.h:125](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_coth` | `gsl_complex z` | `z` | cosh(z)/sinh(z) | [complex/gsl_complex_math.h:127](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arcsinh` | `gsl_complex z` | `z` | log(z + √(z²+1)) | [complex/gsl_complex_math.h:131](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccosh` | `gsl_complex z` | `z` | log(z + √(z²−1)) | [complex/gsl_complex_math.h:132](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arctanh` | `gsl_complex z` | `z` | (1/2)·log((1+z)/(1−z)) | [complex/gsl_complex_math.h:136](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arcsech` | `gsl_complex z` | `z` | arccosh(1/z) | [complex/gsl_complex_math.h:134](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccsch` | `gsl_complex z` | `z` | arcsinh(1/z) | [complex/gsl_complex_math.h:135](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccoth` | `gsl_complex z` | `z` | arctanh(1/z) | [complex/gsl_complex_math.h:138](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sqrt_real` | `double x` | `z` | √x extended: x≥0 → (√x,0), x<0 → (0,√−x) | [complex/gsl_complex_math.h:88](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arcsin_real` | `double x` | `z` | arcsin(x) extended to \|x\|>1 | [complex/gsl_complex_math.h:110](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccos_real` | `double x` | `z` | arccos(x) extended to \|x\|>1 | [complex/gsl_complex_math.h:112](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arcsec_real` | `double x` | `z` | arcsec(x) = arccos(1/x), extended domain | [complex/gsl_complex_math.h:114](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccsc_real` | `double x` | `z` | arccsc(x) = arcsin(1/x), extended domain | [complex/gsl_complex_math.h:116](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arccosh_real` | `double x` | `z` | arccosh(x): x≥1→(acosh(x),0), x<1→(0,acos(x)) | [complex/gsl_complex_math.h:133](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_arctanh_real` | `double x` | `z` | arctanh(x) extended to \|x\|≥1 | [complex/gsl_complex_math.h:137](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_add` | `gsl_complex a, gsl_complex b` | `z` | a + b | [complex/gsl_complex_math.h:66](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sub` | `gsl_complex a, gsl_complex b` | `z` | a − b | [complex/gsl_complex_math.h:67](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_mul` | `gsl_complex a, gsl_complex b` | `z` | a · b | [complex/gsl_complex_math.h:68](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_div` | `gsl_complex a, gsl_complex b` | `z` | a / b, overflow-scaled | [complex/gsl_complex_math.h:69](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_pow` | `gsl_complex a, gsl_complex b` | `z` | a^b = exp(b·log(a)) | [complex/gsl_complex_math.h:90](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_log_b` | `gsl_complex a, gsl_complex b` | `z` | log_b(a) = log(a)/log(b) | [complex/gsl_complex_math.h:96](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_add_real` | `gsl_complex z, double x` | `z` | z + x | [complex/gsl_complex_math.h:71](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sub_real` | `gsl_complex z, double x` | `z` | z − x | [complex/gsl_complex_math.h:72](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_mul_real` | `gsl_complex z, double x` | `z` | z · x | [complex/gsl_complex_math.h:73](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_div_real` | `gsl_complex z, double x` | `z` | z / x | [complex/gsl_complex_math.h:74](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_add_imag` | `gsl_complex z, double y` | `z` | z + iy | [complex/gsl_complex_math.h:76](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_sub_imag` | `gsl_complex z, double y` | `z` | z − iy | [complex/gsl_complex_math.h:77](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_mul_imag` | `gsl_complex z, double y` | `z` | z · iy = (−im·y, re·y) | [complex/gsl_complex_math.h:78](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_div_imag` | `gsl_complex z, double y` | `z` | z / (iy) = (im/y, −re/y) | [complex/gsl_complex_math.h:79](reference/gsl/complex/gsl_complex_math.h) | ✓ | |
| `gsl_complex_pow_real` | `gsl_complex z, double x` | `z` | z^x, real exponent: r^x·(cos(x·arg), sin(x·arg)) | [complex/gsl_complex_math.h:91](reference/gsl/complex/gsl_complex_math.h) | ✓ | |

---

## 2. Polynomials (`gsl_poly_*`)

Sorted: single-point evaluation → array evaluation → divided differences → root finding.

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_poly_eval` | `const double c[], int len, double x` | `double` | Horner evaluation: c₀ + c₁x + … + c_{n-1}x^{n-1} | [poly/gsl_poly.h:48](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_complex_eval` | `const double c[], int len, gsl_complex z` | `z` | Horner with real coefficients, complex argument | [poly/gsl_poly.h:51](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_complex_poly_complex_eval` | `const gsl_complex c[], int len, gsl_complex z` | `z` | Horner with complex coefficients and argument | [poly/gsl_poly.h:54](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_solve_quadratic` | `double a, double b, double c, double* x0, double* x1` | `int` | Solve ax²+bx+c=0, returns number of real roots | [poly/gsl_poly.h:141](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_solve_cubic` | `double a, double b, double c, double* x0, double* x1, double* x2` | `int` | Solve x³+ax²+bx+c=0, returns number of real roots | [poly/gsl_poly.h:155](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_complex_solve_quadratic` | `double a, double b, double c, gsl_complex* z0, gsl_complex* z1` | `int` | Quadratic with complex roots always returned | [poly/gsl_poly.h:145](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_complex_solve_cubic` | `double a, double b, double c, gsl_complex* z0, gsl_complex* z1, gsl_complex* z2` | `int` | Cubic with 3 complex roots always returned | [poly/gsl_poly.h:159](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_eval_derivs` | `const double c[], size_t n, double x, double res[], size_t k` | `int` | Evaluates P(x), P'(x), …, P^(k−1)(x) at x | [poly/gsl_poly.h:56](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_dd_eval` | `const double dd[], const double xa[], size_t size, double x` | `double` | Evaluate Newton divided-difference polynomial via Neville | [poly/gsl_poly.h:112](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_dd_init` | `double dd[], const double x[], const double y[], size_t size` | `int` | Build divided-difference table from (xᵢ, yᵢ) pairs | [poly/gsl_poly.h:108](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_dd_taylor` | `double coeff[], double x0, const double dd[], const double xa[], size_t size, double work[]` | `int` | Convert divided-difference form to Taylor series about x0 | [poly/gsl_poly.h:128](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_dd_hermite_init` | `double dd[], double xa[], const double x[], const double y[], const double dy[], size_t size` | `int` | Hermite divided differences including derivative values | [poly/gsl_poly.h:133](reference/gsl/poly/gsl_poly.h) | | |
| `gsl_poly_complex_solve` | `const double a[], size_t len, gsl_poly_complex_workspace* w, gsl_complex_packed_ptr z` | `int` | Roots of degree (len−1) polynomial via companion matrix QR | [poly/gsl_poly.h:177](reference/gsl/poly/gsl_poly.h) | | |

---

## 3. Special Functions (`gsl_sf_*`)

Each function exists in two forms: `double gsl_sf_X(params)` (simple, direct return) and `int gsl_sf_X_e(params, result*)` (extended, writes `{val, err}`). The simple form is listed here. Sorted within group by parameter count/complexity.

### 3a. Single Real Input

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_sf_sin` | `double x` | `double` | sin(x) with error tracking | [specfunc/gsl_sf_trig.h:46](reference/gsl/specfunc/gsl_sf_trig.h) | S | G H C |
| `gsl_sf_cos` | `double x` | `double` | cos(x) with error tracking | [specfunc/gsl_sf_trig.h:52](reference/gsl/specfunc/gsl_sf_trig.h) | S | G H C |
| `gsl_sf_sinc` | `double x` | `double` | sinc(x) = sin(πx)/(πx) | [specfunc/gsl_sf_trig.h:87](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_sin_pi` | `double x` | `double` | sin(πx), exact for integer x | [specfunc/gsl_sf_sincos_pi.h:46](reference/gsl/specfunc/gsl_sf_sincos_pi.h) | S | C |
| `gsl_sf_cos_pi` | `double x` | `double` | cos(πx), exact for integer x | [specfunc/gsl_sf_sincos_pi.h:52](reference/gsl/specfunc/gsl_sf_sincos_pi.h) | S | C |
| `gsl_sf_lnsinh` | `double x` | `double` | log(sinh(x)) | [specfunc/gsl_sf_trig.h:95](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_lncosh` | `double x` | `double` | log(cosh(x)) | [specfunc/gsl_sf_trig.h:103](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_angle_restrict_symm` | `double* theta` | `int` | Restrict θ to (−π, π] in-place | [specfunc/gsl_sf_trig.h:133](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_angle_restrict_pos` | `double* theta` | `int` | Restrict θ to [0, 2π) in-place | [specfunc/gsl_sf_trig.h:142](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_exp` | `double x` | `double` | eˣ with error estimate | [specfunc/gsl_sf_exp.h:46](reference/gsl/specfunc/gsl_sf_exp.h) | S | G H C |
| `gsl_sf_expm1` | `double x` | `double` | eˣ−1, accurate for small x | [specfunc/gsl_sf_exp.h:76](reference/gsl/specfunc/gsl_sf_exp.h) | S | C |
| `gsl_sf_exprel` | `double x` | `double` | (eˣ−1)/x, accurate near x=0 | [specfunc/gsl_sf_exp.h:84](reference/gsl/specfunc/gsl_sf_exp.h) | S | |
| `gsl_sf_exprel_2` | `double x` | `double` | 2(eˣ−1−x)/x² | [specfunc/gsl_sf_exp.h:92](reference/gsl/specfunc/gsl_sf_exp.h) | S | |
| `gsl_sf_log` | `double x` | `double` | log(x) | [specfunc/gsl_sf_log.h:45](reference/gsl/specfunc/gsl_sf_log.h) | S | G H C |
| `gsl_sf_log_abs` | `double x` | `double` | log\|x\| | [specfunc/gsl_sf_log.h:53](reference/gsl/specfunc/gsl_sf_log.h) | S | |
| `gsl_sf_log_1plusx` | `double x` | `double` | log(1+x), accurate near x=0 | [specfunc/gsl_sf_log.h:70](reference/gsl/specfunc/gsl_sf_log.h) | S | C |
| `gsl_sf_log_1plusx_mx` | `double x` | `double` | log(1+x)−x | [specfunc/gsl_sf_log.h:78](reference/gsl/specfunc/gsl_sf_log.h) | S | |
| `gsl_sf_erf` | `double x` | `double` | erf(x) = (2/√π)∫₀ˣ e^(−t²) dt | [specfunc/gsl_sf_erf.h:63](reference/gsl/specfunc/gsl_sf_erf.h) | S | C |
| `gsl_sf_erfc` | `double x` | `double` | erfc(x) = 1−erf(x), stable for large x | [specfunc/gsl_sf_erf.h:46](reference/gsl/specfunc/gsl_sf_erf.h) | S | C |
| `gsl_sf_log_erfc` | `double x` | `double` | log(erfc(x)) | [specfunc/gsl_sf_erf.h:54](reference/gsl/specfunc/gsl_sf_erf.h) | S | |
| `gsl_sf_erf_Z` | `double x` | `double` | Z(x) = e^(−x²/2)/√(2π) — standard normal PDF | [specfunc/gsl_sf_erf.h:74](reference/gsl/specfunc/gsl_sf_erf.h) | S | |
| `gsl_sf_erf_Q` | `double x` | `double` | Q(x) = P(X>x), X∼N(0,1) — normal tail | [specfunc/gsl_sf_erf.h:75](reference/gsl/specfunc/gsl_sf_erf.h) | S | |
| `gsl_sf_hazard` | `double x` | `double` | h(x) = Z(x)/Q(x) — inverse Mills ratio | [specfunc/gsl_sf_erf.h:86](reference/gsl/specfunc/gsl_sf_erf.h) | S | |
| `gsl_sf_dawson` | `double x` | `double` | Daw(x) = e^(−x²)∫₀ˣ e^(t²) dt | [specfunc/gsl_sf_dawson.h:47](reference/gsl/specfunc/gsl_sf_dawson.h) | S | |
| `gsl_sf_expint_E1` | `double x` | `double` | E₁(x) = ∫ₓ∞ e^(−t)/t dt, x≠0 | [specfunc/gsl_sf_expint.h:47](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_expint_E2` | `double x` | `double` | E₂(x) = ∫₁∞ e^(−xt)/t² dt, x≠0 | [specfunc/gsl_sf_expint.h:56](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_expint_E1_scaled` | `double x` | `double` | eˣ·E₁(x), x≠0 | [specfunc/gsl_sf_expint.h:74](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_expint_E2_scaled` | `double x` | `double` | eˣ·E₂(x), x≠0 | [specfunc/gsl_sf_expint.h:83](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_expint_Ei` | `double x` | `double` | Ei(x) = PV∫₋∞ˣ eᵗ/t dt, x≠0 | [specfunc/gsl_sf_expint.h:101](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_expint_Ei_scaled` | `double x` | `double` | e^(−x)·Ei(x), x≠0 | [specfunc/gsl_sf_expint.h:110](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_Shi` | `double x` | `double` | Shi(x) = ∫₀ˣ sinh(t)/t dt | [specfunc/gsl_sf_expint.h:118](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_Chi` | `double x` | `double` | Chi(x) = γ_E + log(x) + ∫₀ˣ (cosh(t)−1)/t dt, x≠0 | [specfunc/gsl_sf_expint.h:127](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_expint_3` | `double x` | `double` | Ei₃(x) = ∫₀ˣ e^(−t³) dt, x≥0 | [specfunc/gsl_sf_expint.h:136](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_Si` | `double x` | `double` | Si(x) = ∫₀ˣ sin(t)/t dt | [specfunc/gsl_sf_expint.h:144](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_Ci` | `double x` | `double` | Ci(x) = −∫ₓ∞ cos(t)/t dt, x>0 | [specfunc/gsl_sf_expint.h:153](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_atanint` | `double x` | `double` | AtanInt(x) = ∫₀ˣ arctan(t)/t dt | [specfunc/gsl_sf_expint.h:162](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_clausen` | `double x` | `double` | Cl₂(x) = −∫₀ˣ log\|2 sin(t/2)\| dt | [specfunc/gsl_sf_clausen.h:47](reference/gsl/specfunc/gsl_sf_clausen.h) | S | |
| `gsl_sf_dilog` | `double x` | `double` | Li₂(x) = −∫₀ˣ log(1−s)/s ds | [specfunc/gsl_sf_dilog.h:53](reference/gsl/specfunc/gsl_sf_dilog.h) | S | |
| `gsl_sf_lambert_W0` | `double x` | `double` | W₀(x): principal branch of W·eᵂ=x, x≥−1/e | [specfunc/gsl_sf_lambert.h:50](reference/gsl/specfunc/gsl_sf_lambert.h) | S | |
| `gsl_sf_lambert_Wm1` | `double x` | `double` | W₋₁(x): secondary branch, −1/e≤x<0 | [specfunc/gsl_sf_lambert.h:64](reference/gsl/specfunc/gsl_sf_lambert.h) | S | |
| `gsl_sf_synchrotron_1` | `double x` | `double` | x·∫ₓ∞ K_{5/3}(t) dt | [specfunc/gsl_sf_synchrotron.h:46](reference/gsl/specfunc/gsl_sf_synchrotron.h) | S | |
| `gsl_sf_synchrotron_2` | `double x` | `double` | x·K_{2/3}(x) | [specfunc/gsl_sf_synchrotron.h:55](reference/gsl/specfunc/gsl_sf_synchrotron.h) | S | |
| `gsl_sf_transport_2` | `double x` | `double` | J₂(x) = ∫₀ˣ t²eᵗ/(eᵗ−1)² dt | [specfunc/gsl_sf_transport.h:49](reference/gsl/specfunc/gsl_sf_transport.h) | S | |
| `gsl_sf_transport_3` | `double x` | `double` | J₃(x) | [specfunc/gsl_sf_transport.h:57](reference/gsl/specfunc/gsl_sf_transport.h) | S | |
| `gsl_sf_transport_4` | `double x` | `double` | J₄(x) | [specfunc/gsl_sf_transport.h:65](reference/gsl/specfunc/gsl_sf_transport.h) | S | |
| `gsl_sf_transport_5` | `double x` | `double` | J₅(x) | [specfunc/gsl_sf_transport.h:73](reference/gsl/specfunc/gsl_sf_transport.h) | S | |
| `gsl_sf_debye_1` | `double x` | `double` | D₁(x) = (1/x)∫₀ˣ t/(eᵗ−1) dt | [specfunc/gsl_sf_debye.h:48](reference/gsl/specfunc/gsl_sf_debye.h) | S | |
| `gsl_sf_debye_2` | `double x` | `double` | D₂(x) | [specfunc/gsl_sf_debye.h:56](reference/gsl/specfunc/gsl_sf_debye.h) | S | |
| `gsl_sf_debye_3` | `double x` | `double` | D₃(x) | [specfunc/gsl_sf_debye.h:64](reference/gsl/specfunc/gsl_sf_debye.h) | S | |
| `gsl_sf_debye_4` | `double x` | `double` | D₄(x) | [specfunc/gsl_sf_debye.h:72](reference/gsl/specfunc/gsl_sf_debye.h) | S | |
| `gsl_sf_debye_5` | `double x` | `double` | D₅(x) | [specfunc/gsl_sf_debye.h:79](reference/gsl/specfunc/gsl_sf_debye.h) | S | |
| `gsl_sf_debye_6` | `double x` | `double` | D₆(x) | [specfunc/gsl_sf_debye.h:86](reference/gsl/specfunc/gsl_sf_debye.h) | S | |
| `gsl_sf_fermi_dirac_m1` | `double x` | `double` | F₋₁(x) = e^x/(1+e^x) | [specfunc/gsl_sf_fermi_dirac.h:56](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_fermi_dirac_0` | `double x` | `double` | F₀(x) = log(1+eˣ) | [specfunc/gsl_sf_fermi_dirac.h:64](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_fermi_dirac_1` | `double x` | `double` | F₁(x) | [specfunc/gsl_sf_fermi_dirac.h:72](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_fermi_dirac_2` | `double x` | `double` | F₂(x) | [specfunc/gsl_sf_fermi_dirac.h:80](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_fermi_dirac_mhalf` | `double x` | `double` | F₋½(x) | [specfunc/gsl_sf_fermi_dirac.h:97](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_fermi_dirac_half` | `double x` | `double` | F½(x) | [specfunc/gsl_sf_fermi_dirac.h:105](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_fermi_dirac_3half` | `double x` | `double` | F³/₂(x) | [specfunc/gsl_sf_fermi_dirac.h:113](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_gamma` | `double x` | `double` | Γ(x), Lanczos approximation | [specfunc/gsl_sf_gamma.h:67](reference/gsl/specfunc/gsl_sf_gamma.h) | S | C |
| `gsl_sf_lngamma` | `double x` | `double` | log\|Γ(x)\| | [specfunc/gsl_sf_gamma.h:48](reference/gsl/specfunc/gsl_sf_gamma.h) | S | C |
| `gsl_sf_gammastar` | `double x` | `double` | Γ*(x) = Γ(x)/(√(2π) x^(x−½) e^(−x)) | [specfunc/gsl_sf_gamma.h:78](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_gammainv` | `double x` | `double` | 1/Γ(x), finite at poles | [specfunc/gsl_sf_gamma.h:87](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_psi` | `double x` | `double` | ψ(x) = Γ'(x)/Γ(x) — digamma | [specfunc/gsl_sf_psi.h:61](reference/gsl/specfunc/gsl_sf_psi.h) | S | |
| `gsl_sf_psi_1` | `double x` | `double` | ψ₁(x) = d²log Γ(x)/dx² — trigamma | [specfunc/gsl_sf_psi.h:99](reference/gsl/specfunc/gsl_sf_psi.h) | S | |
| `gsl_sf_psi_1piy` | `double y` | `double` | ψ(1+iy) for real y | [specfunc/gsl_sf_psi.h:69](reference/gsl/specfunc/gsl_sf_psi.h) | S | |
| `gsl_sf_zeta` | `double s` | `double` | ζ(s) Riemann zeta, s≠1 | [specfunc/gsl_sf_zeta.h:57](reference/gsl/specfunc/gsl_sf_zeta.h) | S | |
| `gsl_sf_zetam1` | `double s` | `double` | ζ(s)−1 | [specfunc/gsl_sf_zeta.h:68](reference/gsl/specfunc/gsl_sf_zeta.h) | S | |
| `gsl_sf_eta` | `double s` | `double` | η(s) = (1−2^(1−s))·ζ(s) Dirichlet eta | [specfunc/gsl_sf_zeta.h:107](reference/gsl/specfunc/gsl_sf_zeta.h) | S | |
| `gsl_sf_bessel_J0` | `double x` | `double` | J₀(x) regular cylindrical Bessel | [specfunc/gsl_sf_bessel.h:48](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_J1` | `double x` | `double` | J₁(x) | [specfunc/gsl_sf_bessel.h:56](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_Y0` | `double x` | `double` | Y₀(x) irregular cylindrical Bessel | [specfunc/gsl_sf_bessel.h:80](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_Y1` | `double x` | `double` | Y₁(x) | [specfunc/gsl_sf_bessel.h:89](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_I0` | `double x` | `double` | I₀(x) modified cylindrical Bessel, regular | [specfunc/gsl_sf_bessel.h:114](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_I1` | `double x` | `double` | I₁(x) | [specfunc/gsl_sf_bessel.h:122](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_K0` | `double x` | `double` | K₀(x) modified cylindrical Bessel, irregular | [specfunc/gsl_sf_bessel.h:183](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_K1` | `double x` | `double` | K₁(x) | [specfunc/gsl_sf_bessel.h:192](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_I0_scaled` | `double x` | `double` | e^(−\|x\|)·I₀(x) | [specfunc/gsl_sf_bessel.h:147](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_I1_scaled` | `double x` | `double` | e^(−\|x\|)·I₁(x) | [specfunc/gsl_sf_bessel.h:156](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_K0_scaled` | `double x` | `double` | e^x·K₀(x) | [specfunc/gsl_sf_bessel.h:219](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_K1_scaled` | `double x` | `double` | e^x·K₁(x) | [specfunc/gsl_sf_bessel.h:229](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_j0` | `double x` | `double` | j₀(x) = sin(x)/x — spherical Bessel | [specfunc/gsl_sf_bessel.h:255](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_j1` | `double x` | `double` | j₁(x) = sin(x)/x²−cos(x)/x | [specfunc/gsl_sf_bessel.h:263](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_y0` | `double x` | `double` | y₀(x) irregular spherical Bessel | [specfunc/gsl_sf_bessel.h:303](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_y1` | `double x` | `double` | y₁(x) | [specfunc/gsl_sf_bessel.h:311](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_legendre_P1` | `double x` | `double` | P₁(x) = x | [specfunc/gsl_sf_legendre.h:79](reference/gsl/specfunc/gsl_sf_legendre.h) | S | |
| `gsl_sf_legendre_P2` | `double x` | `double` | P₂(x) = (3x²−1)/2 | [specfunc/gsl_sf_legendre.h:80](reference/gsl/specfunc/gsl_sf_legendre.h) | S | |
| `gsl_sf_legendre_P3` | `double x` | `double` | P₃(x) = (5x³−3x)/2 | [specfunc/gsl_sf_legendre.h:81](reference/gsl/specfunc/gsl_sf_legendre.h) | S | |
| `gsl_sf_legendre_Q0` | `double x` | `double` | Q₀(x) = ½ log((1+x)/(1−x)) | [specfunc/gsl_sf_legendre.h:89](reference/gsl/specfunc/gsl_sf_legendre.h) | S | |
| `gsl_sf_legendre_Q1` | `double x` | `double` | Q₁(x) = x·Q₀(x)−1 | [specfunc/gsl_sf_legendre.h:97](reference/gsl/specfunc/gsl_sf_legendre.h) | S | |

### 3b. Single Integer Input

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_sf_fact` | `unsigned int n` | `double` | n! | [specfunc/gsl_sf_gamma.h:120](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_doublefact` | `unsigned int n` | `double` | n!! | [specfunc/gsl_sf_gamma.h:128](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_lnfact` | `unsigned int n` | `double` | log(n!) | [specfunc/gsl_sf_gamma.h:137](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_lndoublefact` | `unsigned int n` | `double` | log(n!!) | [specfunc/gsl_sf_gamma.h:145](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_zeta_int` | `int n` | `double` | ζ(n) for integer n | [specfunc/gsl_sf_zeta.h:47](reference/gsl/specfunc/gsl_sf_zeta.h) | S | |
| `gsl_sf_zetam1_int` | `int n` | `double` | ζ(n)−1 | [specfunc/gsl_sf_zeta.h:79](reference/gsl/specfunc/gsl_sf_zeta.h) | S | |
| `gsl_sf_eta_int` | `int n` | `double` | η(n) Dirichlet eta for integer n | [specfunc/gsl_sf_zeta.h:98](reference/gsl/specfunc/gsl_sf_zeta.h) | S | |
| `gsl_sf_psi_int` | `int n` | `double` | ψ(n) digamma for integer n | [specfunc/gsl_sf_psi.h:52](reference/gsl/specfunc/gsl_sf_psi.h) | S | |
| `gsl_sf_psi_1_int` | `int n` | `double` | ψ₁(n) trigamma for integer n | [specfunc/gsl_sf_psi.h:90](reference/gsl/specfunc/gsl_sf_psi.h) | S | |
| `gsl_sf_bessel_zero_J0` | `unsigned int s` | `double` | s-th zero of J₀ | [specfunc/gsl_sf_bessel.h:528](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_zero_J1` | `unsigned int s` | `double` | s-th zero of J₁ | [specfunc/gsl_sf_bessel.h:536](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_hermite` | `int n, double x` | `double` | H_n(x) physicists' Hermite polynomial | [specfunc/gsl_sf_hermite.h:46](reference/gsl/specfunc/gsl_sf_hermite.h) | S | |
| `gsl_sf_hermite_prob` | `int n, double x` | `double` | He_n(x) probabilists' Hermite polynomial | [specfunc/gsl_sf_hermite.h:42](reference/gsl/specfunc/gsl_sf_hermite.h) | S | |

### 3c. Two Real Inputs

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_sf_multiply` | `double x, double y` | `double` | x·y with error estimate | [specfunc/gsl_sf_elementary.h:47](reference/gsl/specfunc/gsl_sf_elementary.h) | S | |
| `gsl_sf_pow_int` | `double x, int n` | `double` | xⁿ via repeated squaring, O(log n) | [specfunc/gsl_sf_pow_int.h:44](reference/gsl/specfunc/gsl_sf_pow_int.h) | S | C |
| `gsl_sf_exprel_n` | `int n, double x` | `double` | n!(eˣ − Σxᵏ/k!)/xⁿ | [specfunc/gsl_sf_exp.h:103](reference/gsl/specfunc/gsl_sf_exp.h) | S | |
| `gsl_sf_expint_En` | `int n, double x` | `double` | Eₙ(x) = ∫₁∞ e^(−xt)/tⁿ dt, x≠0 | [specfunc/gsl_sf_expint.h:65](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_expint_En_scaled` | `int n, double x` | `double` | eˣ·Eₙ(x), x≠0 | [specfunc/gsl_sf_expint.h:91](reference/gsl/specfunc/gsl_sf_expint.h) | S | |
| `gsl_sf_exp_mult` | `double x, double y` | `double` | y·eˣ with overflow handling | [specfunc/gsl_sf_exp.h:61](reference/gsl/specfunc/gsl_sf_exp.h) | S | |
| `gsl_sf_hzeta` | `double s, double q` | `double` | ζ(s,q) = Σ(k+q)^(−s), k=0..∞ Hurwitz zeta | [specfunc/gsl_sf_zeta.h:89](reference/gsl/specfunc/gsl_sf_zeta.h) | S | |
| `gsl_sf_fermi_dirac_int` | `int j, double x` | `double` | Fⱼ(x) for general integer order j | [specfunc/gsl_sf_fermi_dirac.h:89](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_fermi_dirac_inc_0` | `double x, double b` | `double` | F₀^inc(x,b) incomplete Fermi-Dirac | [specfunc/gsl_sf_fermi_dirac.h:121](reference/gsl/specfunc/gsl_sf_fermi_dirac.h) | S | |
| `gsl_sf_beta` | `double a, double b` | `double` | B(a,b) = Γ(a)Γ(b)/Γ(a+b) | [specfunc/gsl_sf_gamma.h:267](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_lnbeta` | `double a, double b` | `double` | log B(a,b) | [specfunc/gsl_sf_gamma.h:255](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_poch` | `double a, double x` | `double` | (a)_x = Γ(a+x)/Γ(a) Pochhammer symbol | [specfunc/gsl_sf_gamma.h:196](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_lnpoch` | `double a, double x` | `double` | log\|(a)_x\| | [specfunc/gsl_sf_gamma.h:173](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_pochrel` | `double a, double x` | `double` | ((a)_x − 1)/x | [specfunc/gsl_sf_gamma.h:206](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_gamma_inc` | `double a, double x` | `double` | Γ(a,x) = ∫ₓ∞ t^(a−1)e^(−t) dt upper incomplete gamma | [specfunc/gsl_sf_gamma.h:245](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_gamma_inc_Q` | `double a, double x` | `double` | Q(a,x) = Γ(a,x)/Γ(a) regularized upper incomplete gamma | [specfunc/gsl_sf_gamma.h:220](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_gamma_inc_P` | `double a, double x` | `double` | P(a,x) = 1−Q(a,x) regularized lower | [specfunc/gsl_sf_gamma.h:232](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_lngamma_sgn` | `double x, double* sgn` | `double` | log\|Γ(x)\|; writes sign(Γ(x)) to *sgn | [specfunc/gsl_sf_gamma.h:58](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_lngamma_complex` | `double zr, double zi` | `double` | log\|Γ(zr+i·zi)\| and arg(Γ) for complex z | [specfunc/gsl_sf_gamma.h:103](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_bessel_Jn` | `int n, double x` | `double` | Jₙ(x) order-n cylindrical Bessel | [specfunc/gsl_sf_bessel.h:64](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_Yn` | `int n, double x` | `double` | Yₙ(x) | [specfunc/gsl_sf_bessel.h:98](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_In` | `int n, double x` | `double` | Iₙ(x) | [specfunc/gsl_sf_bessel.h:130](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_Kn` | `int n, double x` | `double` | Kₙ(x) | [specfunc/gsl_sf_bessel.h:201](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_In_scaled` | `int n, double x` | `double` | e^(−\|x\|)·Iₙ(x) | [specfunc/gsl_sf_bessel.h:165](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_jl` | `int l, double x` | `double` | jₗ(x) spherical Bessel order l | [specfunc/gsl_sf_bessel.h:280](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_yl` | `int l, double x` | `double` | yₗ(x) spherical Bessel irregular | [specfunc/gsl_sf_bessel.h:327](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_il_scaled` | `int l, double x` | `double` | scaled modified spherical iₗ | [specfunc/gsl_sf_bessel.h:377](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_kl_scaled` | `int l, double x` | `double` | scaled modified spherical kₗ | [specfunc/gsl_sf_bessel.h:428](reference/gsl/specfunc/gsl_sf_bessel.h) | S | |
| `gsl_sf_bessel_zero_Jnu` | `double nu, unsigned int s` | `double` | s-th zero of Jᵥ for real order ν | [specfunc/gsl_sf_bessel.h:544](reference/gsl/specfunc/gsl_sf_bessel.h) | | |
| `gsl_sf_legendre_Pl` | `int l, double x` | `double` | Pₗ(x) via Bonnet recurrence | [specfunc/gsl_sf_legendre.h:48](reference/gsl/specfunc/gsl_sf_legendre.h) | S | |
| `gsl_sf_legendre_Ql` | `int l, double x` | `double` | Qₗ(x) second-kind Legendre | [specfunc/gsl_sf_legendre.h:105](reference/gsl/specfunc/gsl_sf_legendre.h) | S | |
| `gsl_sf_gegenpoly_1` | `double lambda, double x` | `double` | C₁^λ(x) Gegenbauer polynomial | [specfunc/gsl_sf_gegenbauer.h:48](reference/gsl/specfunc/gsl_sf_gegenbauer.h) | S | |
| `gsl_sf_gegenpoly_2` | `double lambda, double x` | `double` | C₂^λ(x) | [specfunc/gsl_sf_gegenbauer.h:49](reference/gsl/specfunc/gsl_sf_gegenbauer.h) | S | |
| `gsl_sf_gegenpoly_3` | `double lambda, double x` | `double` | C₃^λ(x) | [specfunc/gsl_sf_gegenbauer.h:50](reference/gsl/specfunc/gsl_sf_gegenbauer.h) | S | |
| `gsl_sf_laguerre_1` | `double a, double x` | `double` | L₁^a(x) generalized Laguerre | [specfunc/gsl_sf_laguerre.h:51](reference/gsl/specfunc/gsl_sf_laguerre.h) | S | |
| `gsl_sf_laguerre_2` | `double a, double x` | `double` | L₂^a(x) | [specfunc/gsl_sf_laguerre.h:52](reference/gsl/specfunc/gsl_sf_laguerre.h) | S | |
| `gsl_sf_laguerre_3` | `double a, double x` | `double` | L₃^a(x) | [specfunc/gsl_sf_laguerre.h:53](reference/gsl/specfunc/gsl_sf_laguerre.h) | S | |
| `gsl_sf_airy_Ai` | `double x, gsl_mode_t mode` | `double` | Ai(x) Airy function (solution to y''=xy) | [specfunc/gsl_sf_airy.h:46](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_airy_Bi` | `double x, gsl_mode_t mode` | `double` | Bi(x) Airy function second kind | [specfunc/gsl_sf_airy.h:54](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_airy_Ai_deriv` | `double x, gsl_mode_t mode` | `double` | Ai'(x) | [specfunc/gsl_sf_airy.h:82](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_airy_Bi_deriv` | `double x, gsl_mode_t mode` | `double` | Bi'(x) | [specfunc/gsl_sf_airy.h:90](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_airy_Ai_scaled` | `double x, gsl_mode_t mode` | `double` | Ai(x)·e^(2/3·x^(3/2)) scaled | [specfunc/gsl_sf_airy.h:64](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_airy_Bi_scaled` | `double x, gsl_mode_t mode` | `double` | Bi(x) scaled | [specfunc/gsl_sf_airy.h:74](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_airy_zero_Ai` | `unsigned int s` | `double` | s-th zero of Ai(x) | [specfunc/gsl_sf_airy.h:116](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_airy_zero_Bi` | `unsigned int s` | `double` | s-th zero of Bi(x) | [specfunc/gsl_sf_airy.h:122](reference/gsl/specfunc/gsl_sf_airy.h) | S | |
| `gsl_sf_ellint_Kcomp` | `double k, gsl_mode_t mode` | `double` | K(k) = ∫₀¹ dt/√((1−t²)(1−k²t²)) complete elliptic | [specfunc/gsl_sf_ellint.h:49](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_Ecomp` | `double k, gsl_mode_t mode` | `double` | E(k) complete elliptic integral of second kind | [specfunc/gsl_sf_ellint.h:52](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_mathieu_a` | `int order, double q` | `double` | aₙ(q) even Mathieu characteristic value | [specfunc/gsl_sf_mathieu.h:71](reference/gsl/specfunc/gsl_sf_mathieu.h) | S | |
| `gsl_sf_mathieu_b` | `int order, double q` | `double` | bₙ(q) odd Mathieu characteristic value | [specfunc/gsl_sf_mathieu.h:73](reference/gsl/specfunc/gsl_sf_mathieu.h) | S | |
| `gsl_sf_choose` | `unsigned int n, unsigned int m` | `double` | C(n,m) = n!/(m!(n−m)!) | [specfunc/gsl_sf_gamma.h:161](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_lnchoose` | `unsigned int n, unsigned int m` | `double` | log C(n,m) | [specfunc/gsl_sf_gamma.h:153](reference/gsl/specfunc/gsl_sf_gamma.h) | S | |
| `gsl_sf_hydrogenicR_1` | `double Z, double r` | `double` | Hydrogen 1s radial: 2Z^(3/2)·e^(−Zr) | [specfunc/gsl_sf_coulomb.h:46](reference/gsl/specfunc/gsl_sf_coulomb.h) | S | |

### 3d. Two Real Inputs → Two Outputs

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_sf_polar_to_rect` | `double r, double theta, gsl_sf_result* x, gsl_sf_result* y` | `int` | (r,θ) → (x,y) = (r·cosθ, r·sinθ) | [specfunc/gsl_sf_trig.h:110](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_rect_to_polar` | `double x, double y, gsl_sf_result* r, gsl_sf_result* theta` | `int` | (x,y) → (r,θ) = (√(x²+y²), atan2(y,x)) | [specfunc/gsl_sf_trig.h:117](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_complex_dilog_e` | `double r, double theta, gsl_sf_result* re, gsl_sf_result* im` | `int` | Li₂(r·e^(iθ)) → real and imaginary parts | [specfunc/gsl_sf_dilog.h:102](reference/gsl/specfunc/gsl_sf_dilog.h) | S | |
| `gsl_sf_complex_log_e` | `double zr, double zi, gsl_sf_result* lnr, gsl_sf_result* theta` | `int` | log(zr+i·zi) → (log\|z\|, arg(z)) | [specfunc/gsl_sf_log.h:62](reference/gsl/specfunc/gsl_sf_log.h) | S | |
| `gsl_sf_complex_sin_e` | `double zr, double zi, gsl_sf_result* szr, gsl_sf_result* szi` | `int` | sin(z) → real and imaginary parts | [specfunc/gsl_sf_trig.h:65](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_complex_cos_e` | `double zr, double zi, gsl_sf_result* czr, gsl_sf_result* czi` | `int` | cos(z) → real and imaginary parts | [specfunc/gsl_sf_trig.h:72](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_complex_logsin_e` | `double zr, double zi, gsl_sf_result* lszr, gsl_sf_result* lszi` | `int` | log(sin(z)) → real and imaginary parts | [specfunc/gsl_sf_trig.h:79](reference/gsl/specfunc/gsl_sf_trig.h) | S | |
| `gsl_sf_multiply_err_e` | `double x, double dx, double y, double dy, gsl_sf_result* result` | `int` | (x±dx)·(y±dy) with propagated error | [specfunc/gsl_sf_elementary.h:52](reference/gsl/specfunc/gsl_sf_elementary.h) | S | |
| `gsl_sf_elljac_e` | `double u, double m, double* sn, double* cn, double* dn` | `int` | Jacobi elliptic sn, cn, dn all at once | [specfunc/gsl_sf_elljac.h:43](reference/gsl/specfunc/gsl_sf_elljac.h) | S | |

### 3e. Three or More Real Inputs

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_sf_hermite_deriv` | `int m, int n, double x` | `double` | m-th derivative of Hₙ(x) | [specfunc/gsl_sf_hermite.h:48](reference/gsl/specfunc/gsl_sf_hermite.h) | | |
| `gsl_sf_hermite_zero` | `int n, unsigned int s` | `double` | s-th zero of Hₙ(x) | [specfunc/gsl_sf_hermite.h:71](reference/gsl/specfunc/gsl_sf_hermite.h) | | |
| `gsl_sf_gegenpoly_n` | `int n, double lambda, double x` | `double` | Cₙ^λ(x) via recurrence | [specfunc/gsl_sf_gegenbauer.h:59](reference/gsl/specfunc/gsl_sf_gegenbauer.h) | | |
| `gsl_sf_laguerre_n` | `int n, double a, double x` | `double` | Lₙ^a(x) generalized Laguerre | [specfunc/gsl_sf_laguerre.h:63](reference/gsl/specfunc/gsl_sf_laguerre.h) | | |
| `gsl_sf_legendre_Plm` | `int l, int m, double x` | `double` | Pₗᵐ(x) associated Legendre | [specfunc/gsl_sf_legendre.h:126](reference/gsl/specfunc/gsl_sf_legendre.h) | | |
| `gsl_sf_legendre_sphPlm` | `int l, int m, double x` | `double` | Normalized spherical harmonic Pₗᵐ | [specfunc/gsl_sf_legendre.h:165](reference/gsl/specfunc/gsl_sf_legendre.h) | | |
| `gsl_sf_psi_n` | `int n, double x` | `double` | ψₙ(x) = d^n/dx^n ψ(x) polygamma | [specfunc/gsl_sf_psi.h:108](reference/gsl/specfunc/gsl_sf_psi.h) | | |
| `gsl_sf_beta_inc` | `double a, double b, double x` | `double` | I_x(a,b) regularized incomplete beta | [specfunc/gsl_sf_gamma.h:277](reference/gsl/specfunc/gsl_sf_gamma.h) | | |
| `gsl_sf_ellint_Dcomp` | `double k, gsl_mode_t mode` | `double` | D(π/2,k) = RD(0,1−k²,1)/3 complete elliptic D | [specfunc/gsl_sf_ellint.h:57](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_Pcomp` | `double k, double n, gsl_mode_t mode` | `double` | Π(n,k) complete elliptic third kind | [specfunc/gsl_sf_ellint.h:55](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_F` | `double phi, double k, gsl_mode_t mode` | `double` | F(φ,k) incomplete elliptic first kind | [specfunc/gsl_sf_ellint.h:76](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_E` | `double phi, double k, gsl_mode_t mode` | `double` | E(φ,k) incomplete elliptic second kind | [specfunc/gsl_sf_ellint.h:79](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_D` | `double phi, double k, gsl_mode_t mode` | `double` | D(φ,k) = (F−E)/k² | [specfunc/gsl_sf_ellint.h:85](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_RC` | `double x, double y, gsl_mode_t mode` | `double` | Carlson RC(x,y) symmetric form | [specfunc/gsl_sf_ellint.h:98](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_mathieu_ce` | `int order, double q, double x` | `double` | ceₙ(q,x) even angular Mathieu function | [specfunc/gsl_sf_mathieu.h:86](reference/gsl/specfunc/gsl_sf_mathieu.h) | | |
| `gsl_sf_mathieu_se` | `int order, double q, double x` | `double` | seₙ(q,x) odd angular Mathieu function | [specfunc/gsl_sf_mathieu.h:88](reference/gsl/specfunc/gsl_sf_mathieu.h) | | |
| `gsl_sf_hyperg_0F1` | `double c, double x` | `double` | ₀F₁(;c;x) confluent hypergeometric limit | [specfunc/gsl_sf_hyperg.h:48](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_1F1_int` | `int m, int n, double x` | `double` | M(m;n;x) Kummer M with integer parameters | [specfunc/gsl_sf_hyperg.h:57](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_1F1` | `double a, double b, double x` | `double` | ₁F₁(a;b;x) = M(a,b,x) Kummer M | [specfunc/gsl_sf_hyperg.h:66](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_U_int` | `int m, int n, double x` | `double` | U(m;n;x) Tricomi U with integer parameters | [specfunc/gsl_sf_hyperg.h:75](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_U` | `double a, double b, double x` | `double` | U(a,b,x) Kummer U function | [specfunc/gsl_sf_hyperg.h:92](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_2F0` | `double a, double b, double x` | `double` | ₂F₀(a,b;x) asymptotic series | [specfunc/gsl_sf_hyperg.h:149](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hydrogenicR` | `int n, int l, double Z, double r` | `double` | Rₙₗ(r) hydrogenic radial wave function | [specfunc/gsl_sf_coulomb.h:53](reference/gsl/specfunc/gsl_sf_coulomb.h) | | |
| `gsl_sf_ellint_P` | `double phi, double k, double n, gsl_mode_t mode` | `double` | P(φ,k,n) incomplete elliptic third kind | [specfunc/gsl_sf_ellint.h:82](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_hyperg_2F1` | `double a, double b, double c, double x` | `double` | ₂F₁(a,b;c;x) Gauss hypergeometric, \|x\|<1 | [specfunc/gsl_sf_hyperg.h:109](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_2F1_conj` | `double aR, double aI, double c, double x` | `double` | ₂F₁ with conjugate complex parameter pair | [specfunc/gsl_sf_hyperg.h:119](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_2F1_renorm` | `double a, double b, double c, double x` | `double` | ₂F₁(a,b;c;x)/Γ(c) regularized | [specfunc/gsl_sf_hyperg.h:129](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_hyperg_2F1_conj_renorm` | `double aR, double aI, double c, double x` | `double` | ₂F₁(aR+iaI,aR−iaI;c;x)/Γ(c) conjugate-pair regularized | [specfunc/gsl_sf_hyperg.h:139](reference/gsl/specfunc/gsl_sf_hyperg.h) | S | |
| `gsl_sf_mathieu_Mc` | `int kind, int order, double q, double x` | `double` | Mcₙ^(kind)(q,x) radial Mathieu, kind=1,2 | [specfunc/gsl_sf_mathieu.h:99](reference/gsl/specfunc/gsl_sf_mathieu.h) | | |
| `gsl_sf_mathieu_Ms` | `int kind, int order, double q, double x` | `double` | Msₙ^(kind)(q,x) radial Mathieu odd | [specfunc/gsl_sf_mathieu.h:102](reference/gsl/specfunc/gsl_sf_mathieu.h) | | |
| `gsl_sf_ellint_RD` | `double x, double y, double z, gsl_mode_t mode` | `double` | Carlson RD(x,y,z) symmetric form | [specfunc/gsl_sf_ellint.h:101](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_RF` | `double x, double y, double z, gsl_mode_t mode` | `double` | Carlson RF(x,y,z) = ½∫dt/√((t+x)(t+y)(t+z)) | [specfunc/gsl_sf_ellint.h:104](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_ellint_RJ` | `double x, double y, double z, double p, gsl_mode_t mode` | `double` | Carlson RJ(x,y,z,p) fourth symmetric form | [specfunc/gsl_sf_ellint.h:107](reference/gsl/specfunc/gsl_sf_ellint.h) | S | |
| `gsl_sf_coupling_3j` | `int two_ja, int two_jb, int two_jc, int two_ma, int two_mb, int two_mc` | `double` | Wigner 3-j symbol (args are 2×angular momenta) | [specfunc/gsl_sf_coupling.h:49](reference/gsl/specfunc/gsl_sf_coupling.h) | | |
| `gsl_sf_coupling_6j` | `int two_ja, int two_jb, int two_jc, int two_jd, int two_je, int two_jf` | `double` | Wigner 6-j symbol | [specfunc/gsl_sf_coupling.h:63](reference/gsl/specfunc/gsl_sf_coupling.h) | | |
| `gsl_sf_coupling_9j` | `int two_ja, int two_jb, int two_jc, int two_jd, int two_je, int two_jf, int two_jg, int two_jh, int two_ji` | `double` | Wigner 9-j symbol | [specfunc/gsl_sf_coupling.h:94](reference/gsl/specfunc/gsl_sf_coupling.h) | | |
| `gsl_sf_coulomb_wave_FG` | `double eta, double x, double L_F, int k, gsl_sf_result* F, gsl_sf_result* Fp, gsl_sf_result* G, gsl_sf_result* Gp, double* exp_F, double* exp_G` | `int` | Coulomb wave functions F,G and derivatives | [specfunc/gsl_sf_coulomb.h:75](reference/gsl/specfunc/gsl_sf_coulomb.h) | | |

### 3f. Array Output

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_sf_bessel_jl_array` | `int lmax, double x, double arr[]` | `int` | jₗ(x) for l=0…lmax | [specfunc/gsl_sf_bessel.h:287](reference/gsl/specfunc/gsl_sf_bessel.h) | | |
| `gsl_sf_bessel_jl_steed_array` | `int lmax, double x, double arr[]` | `int` | jₗ(x) via Steed's method | [specfunc/gsl_sf_bessel.h:295](reference/gsl/specfunc/gsl_sf_bessel.h) | | |
| `gsl_sf_bessel_Jn_array` | `int nmin, int nmax, double x, double arr[]` | `int` | Jₙ(x) for n=nmin…nmax | [specfunc/gsl_sf_bessel.h:71](reference/gsl/specfunc/gsl_sf_bessel.h) | | |
| `gsl_sf_bessel_Yn_array` | `int nmin, int nmax, double x, double arr[]` | `int` | Yₙ(x) for n=nmin…nmax | [specfunc/gsl_sf_bessel.h:106](reference/gsl/specfunc/gsl_sf_bessel.h) | | |
| `gsl_sf_bessel_In_array` | `int nmin, int nmax, double x, double arr[]` | `int` | Iₙ(x) for n=nmin…nmax | [specfunc/gsl_sf_bessel.h:138](reference/gsl/specfunc/gsl_sf_bessel.h) | | |
| `gsl_sf_bessel_In_scaled_array` | `int nmin, int nmax, double x, double arr[]` | `int` | Scaled Iₙ(x) for n=nmin…nmax | [specfunc/gsl_sf_bessel.h:174](reference/gsl/specfunc/gsl_sf_bessel.h) | | |
| `gsl_sf_legendre_Pl_array` | `int lmax, double x, double arr[]` | `int` | Pₗ(x) for l=0…lmax | [specfunc/gsl_sf_legendre.h:55](reference/gsl/specfunc/gsl_sf_legendre.h) | | |
| `gsl_sf_legendre_Plm_array` | `int lmax, int m, double x, double arr[]` | `int` | Pₗᵐ(x) for l=m…lmax | [specfunc/gsl_sf_legendre.h:134](reference/gsl/specfunc/gsl_sf_legendre.h) | | |
| `gsl_sf_legendre_sphPlm_array` | `int lmax, int m, double x, double arr[]` | `int` | Normalized Pₗᵐ for l=m…lmax | [specfunc/gsl_sf_legendre.h:174](reference/gsl/specfunc/gsl_sf_legendre.h) | | |
| `gsl_sf_gegenpoly_array` | `int nmax, double lambda, double x, double arr[]` | `int` | Cₙ^λ(x) for n=0…nmax | [specfunc/gsl_sf_gegenbauer.h:68](reference/gsl/specfunc/gsl_sf_gegenbauer.h) | | |
| `gsl_sf_hermite_array` | `int nmax, double x, double arr[]` | `int` | Hₙ(x) for n=0…nmax | [specfunc/gsl_sf_hermite.h:58](reference/gsl/specfunc/gsl_sf_hermite.h) | | |
| `gsl_sf_alf_array` | `gsl_sf_alf_t norm, int lmax, double x, double arr[]` | `int` | All associated Legendre Pₗᵐ up to lmax | [specfunc/gsl_sf_alf.h:53](reference/gsl/specfunc/gsl_sf_alf.h) | | |

---

## 4. Statistics (`gsl_stats_*`)

All operate on strided arrays: `data[stride*i]` for i=0…n−1. Sorted: single-pass reductions first, two-pass moments, covariance/correlation, then order statistics.

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_stats_max` | `const double data[], size_t stride, size_t n` | `double` | Maximum element | [statistics/gsl_statistics_double.h:88](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_min` | `const double data[], size_t stride, size_t n` | `double` | Minimum element | [statistics/gsl_statistics_double.h:89](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_max_index` | `const double data[], size_t stride, size_t n` | `size_t` | Index of maximum | [statistics/gsl_statistics_double.h:92](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_min_index` | `const double data[], size_t stride, size_t n` | `size_t` | Index of minimum | [statistics/gsl_statistics_double.h:93](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_minmax` | `const double data[], size_t stride, size_t n, double* min, double* max` | `void` | Both min and max in one pass | [statistics/gsl_statistics_double.h:90](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_minmax_index` | `const double data[], size_t stride, size_t n, size_t* imin, size_t* imax` | `void` | Indices of both min and max | [statistics/gsl_statistics_double.h:94](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_sum` | `const double data[], size_t stride, size_t n` | `double` | Σxᵢ | [statistics/gsl_statistics_double.h](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_mean` | `const double data[], size_t stride, size_t n` | `double` | (1/n) Σxᵢ | [statistics/gsl_statistics_double.h:38](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_tss` | `const double data[], size_t stride, size_t n` | `double` | Total sum of squares Σ(xᵢ−mean)² | [statistics/gsl_statistics_double.h:43](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_tss_m` | `const double data[], size_t stride, size_t n, double mean` | `double` | Total sum of squares given known mean | [statistics/gsl_statistics_double.h:44](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_variance` | `const double data[], size_t stride, size_t n` | `double` | Sample variance (n−1 denominator) | [statistics/gsl_statistics_double.h:39](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_sd` | `const double data[], size_t stride, size_t n` | `double` | Sample standard deviation | [statistics/gsl_statistics_double.h:40](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_variance_with_fixed_mean` | `const double data[], size_t stride, size_t n, double mean` | `double` | Population variance (n denominator) | [statistics/gsl_statistics_double.h:41](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_sd_with_fixed_mean` | `const double data[], size_t stride, size_t n, double mean` | `double` | Population std dev | [statistics/gsl_statistics_double.h:42](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_variance_m` | `const double data[], size_t stride, size_t n, double mean` | `double` | Sample variance given precomputed mean | [statistics/gsl_statistics_double.h:55](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_sd_m` | `const double data[], size_t stride, size_t n, double mean` | `double` | Sample std dev given precomputed mean | [statistics/gsl_statistics_double.h:56](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_absdev` | `const double data[], size_t stride, size_t n` | `double` | Mean absolute deviation from mean | [statistics/gsl_statistics_double.h:46](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_absdev_m` | `const double data[], size_t stride, size_t n, double mean` | `double` | Mean absolute deviation given mean | [statistics/gsl_statistics_double.h:57](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_skew` | `const double data[], size_t stride, size_t n` | `double` | Skewness: (1/n)Σ((xᵢ−m)/σ)³ | [statistics/gsl_statistics_double.h:47](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_skew_m_sd` | `const double data[], size_t stride, size_t n, double mean, double sd` | `double` | Skewness given precomputed mean and sd | [statistics/gsl_statistics_double.h:58](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_kurtosis` | `const double data[], size_t stride, size_t n` | `double` | Excess kurtosis: (1/n)Σ((xᵢ−m)/σ)⁴ − 3 | [statistics/gsl_statistics_double.h:48](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_kurtosis_m_sd` | `const double data[], size_t stride, size_t n, double mean, double sd` | `double` | Kurtosis given mean and sd | [statistics/gsl_statistics_double.h:59](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_lag1_autocorrelation` | `const double data[], size_t stride, size_t n` | `double` | Σ(xᵢ−m)(xᵢ₊₁−m) / tss | [statistics/gsl_statistics_double.h:49](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_lag1_autocorrelation_m` | `const double data[], size_t stride, size_t n, double mean` | `double` | Lag-1 autocorrelation given mean | [statistics/gsl_statistics_double.h:60](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_select` | `double data[], size_t stride, size_t n, size_t k` | `double` | k-th smallest element (modifies data) | [statistics/gsl_statistics_double.h:96](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_median_from_sorted_data` | `const double sorted[], size_t stride, size_t n` | `double` | Median of pre-sorted data | [statistics/gsl_statistics_double.h:98](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_median` | `double data[], size_t stride, size_t n` | `double` | Median (sorts data in place) | [statistics/gsl_statistics_double.h:99](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_quantile_from_sorted_data` | `const double sorted[], size_t stride, size_t n, double f` | `double` | f-quantile, f∈[0,1], sorted input | [statistics/gsl_statistics_double.h:100](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_pvariance` | `const double d1[], size_t s1, size_t n1, const double d2[], size_t s2, size_t n2` | `double` | Pooled variance of two samples | [statistics/gsl_statistics_double.h:85](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_ttest` | `const double d1[], size_t s1, size_t n1, const double d2[], size_t s2, size_t n2` | `double` | Welch t-test statistic | [statistics/gsl_statistics_double.h:86](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_covariance` | `const double d1[], size_t s1, const double d2[], size_t s2, size_t n` | `double` | Sample covariance cov(X,Y) | [statistics/gsl_statistics_double.h:51](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_covariance_m` | `const double d1[], size_t s1, const double d2[], size_t s2, size_t n, double mean1, double mean2` | `double` | Covariance given both means | [statistics/gsl_statistics_double.h:62](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_correlation` | `const double d1[], size_t s1, const double d2[], size_t s2, size_t n` | `double` | Pearson correlation coefficient | [statistics/gsl_statistics_double.h:52](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_spearman` | `const double d1[], size_t s1, const double d2[], size_t s2, size_t n, double work[]` | `double` | Spearman rank correlation | [statistics/gsl_statistics_double.h:53](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_wmean` | `const double w[], size_t wstride, const double data[], size_t stride, size_t n` | `double` | Weighted mean Σwᵢxᵢ/Σwᵢ | [statistics/gsl_statistics_double.h:66](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_wvariance` | `const double w[], size_t wstride, const double data[], size_t stride, size_t n` | `double` | Weighted sample variance | [statistics/gsl_statistics_double.h:67](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_wsd` | `const double w[], size_t wstride, const double data[], size_t stride, size_t n` | `double` | Weighted std dev | [statistics/gsl_statistics_double.h:68](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_wabsdev` | `const double w[], size_t wstride, const double data[], size_t stride, size_t n` | `double` | Weighted mean absolute deviation | [statistics/gsl_statistics_double.h:73](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_wskew` | `const double w[], size_t wstride, const double data[], size_t stride, size_t n` | `double` | Weighted skewness | [statistics/gsl_statistics_double.h:74](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_wkurtosis` | `const double w[], size_t wstride, const double data[], size_t stride, size_t n` | `double` | Weighted kurtosis | [statistics/gsl_statistics_double.h:75](reference/gsl/statistics/gsl_statistics_double.h) | | |
| `gsl_stats_wtss` | `const double w[], size_t wstride, const double data[], size_t stride, size_t n` | `double` | Weighted total sum of squares | [statistics/gsl_statistics_double.h:71](reference/gsl/statistics/gsl_statistics_double.h) | | |

---

## 5. Probability Distributions (`gsl_cdf_*` / `gsl_ran_*_pdf`)

PDF functions are pure math (scalar → scalar). CDF functions compute cumulative probabilities.

### 5a. Probability Density Functions (PDF)

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_ran_flat_pdf` | `double x, double a, double b` | `double` | 1/(b−a) for x∈[a,b] | [randist/gsl_randist.h:72](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_exponential_pdf` | `double x, double mu` | `double` | (1/μ)·e^(−x/μ) | [randist/gsl_randist.h:50](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_laplace_pdf` | `double x, double a` | `double` | (1/2a)·e^(−\|x\|/a) | [randist/gsl_randist.h:187](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_cauchy_pdf` | `double x, double a` | `double` | 1/(πa(1+(x/a)²)) | [randist/gsl_randist.h:56](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_rayleigh_pdf` | `double x, double sigma` | `double` | (x/σ²)·e^(−x²/2σ²) | [randist/gsl_randist.h:178](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_gaussian_pdf` | `double x, double sigma` | `double` | e^(−x²/2σ²)/√(2πσ²) | [randist/gsl_randist.h:83](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_ugaussian_pdf` | `double x` | `double` | e^(−x²/2)/√(2π) standard normal | [randist/gsl_randist.h:87](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_logistic_pdf` | `double x, double a` | `double` | e^(−x/a)/(a(1+e^(−x/a))²) | [randist/gsl_randist.h:146](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_lognormal_pdf` | `double x, double zeta, double sigma` | `double` | e^(−(log x−ζ)²/2σ²)/(xσ√(2π)) | [randist/gsl_randist.h:149](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_chisq_pdf` | `double x, double nu` | `double` | χ²(ν) density: x^(ν/2−1)·e^(−x/2)/… | [randist/gsl_randist.h:59](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_gamma_pdf` | `double x, double a, double b` | `double` | x^(a−1)·e^(−x/b)/(b^a·Γ(a)) | [randist/gsl_randist.h:76](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_beta_pdf` | `double x, double a, double b` | `double` | x^(a−1)·(1−x)^(b−1)/B(a,b) | [randist/gsl_randist.h:42](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_pareto_pdf` | `double x, double a, double b` | `double` | (a/b)·(b/x)^(a+1) | [randist/gsl_randist.h:170](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_weibull_pdf` | `double x, double a, double b` | `double` | (b/a)·(x/a)^(b−1)·e^(−(x/a)^b) | [randist/gsl_randist.h:193](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_fdist_pdf` | `double x, double nu1, double nu2` | `double` | F(ν1,ν2) distribution density | [randist/gsl_randist.h:69](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_tdist_pdf` | `double x, double nu` | `double` | Student's t(ν) density | [randist/gsl_randist.h:184](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_gaussian_tail_pdf` | `double x, double a, double sigma` | `double` | Gaussian tail: N(0,σ²) truncated to x>a | [randist/gsl_randist.h:90](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_bivariate_gaussian_pdf` | `double x, double y, double sigma_x, double sigma_y, double rho` | `double` | Bivariate normal density | [randist/gsl_randist.h:96](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_bernoulli_pdf` | `unsigned int k, double p` | `double` | p^k·(1−p)^(1−k), k∈{0,1} | [randist/gsl_randist.h:39](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_binomial_pdf` | `unsigned int k, double p, unsigned int n` | `double` | C(n,k)·p^k·(1−p)^(n−k) | [randist/gsl_randist.h:47](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_poisson_pdf` | `unsigned int k, double mu` | `double` | e^(−μ)·μ^k/k! | [randist/gsl_randist.h:175](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_geometric_pdf` | `unsigned int k, double p` | `double` | p·(1−p)^(k−1) | [randist/gsl_randist.h:134](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_negative_binomial_pdf` | `unsigned int k, double p, double n` | `double` | Negative binomial PMF | [randist/gsl_randist.h:164](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_hypergeometric_pdf` | `unsigned int k, unsigned int n1, unsigned int n2, unsigned int t` | `double` | Hypergeometric PMF | [randist/gsl_randist.h:137](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_dirichlet_pdf` | `size_t K, const double alpha[], const double theta[]` | `double` | Dirichlet density over K categories | [randist/gsl_randist.h:62](reference/gsl/randist/gsl_randist.h) | | |
| `gsl_ran_dirichlet_lnpdf` | `size_t K, const double alpha[], const double theta[]` | `double` | log Dirichlet density | [randist/gsl_randist.h:63](reference/gsl/randist/gsl_randist.h) | | |

### 5b. Cumulative Distribution Functions (CDF)

P-form = P(X≤x); Q-form = P(X>x) = 1−P. Pinv/Qinv = inverse (quantile).

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_cdf_ugaussian_P` | `double x` | `double` | Φ(x) standard normal CDF | [cdf/gsl_cdf.h:37](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_ugaussian_Q` | `double x` | `double` | 1−Φ(x) standard normal tail | [cdf/gsl_cdf.h:38](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_ugaussian_Pinv` | `double P` | `double` | Φ⁻¹(P) probit function | [cdf/gsl_cdf.h:40](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_ugaussian_Qinv` | `double Q` | `double` | Φ⁻¹(1−Q) | [cdf/gsl_cdf.h:41](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_gaussian_P` | `double x, double sigma` | `double` | Φ(x/σ) | [cdf/gsl_cdf.h:43](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_gaussian_Q` | `double x, double sigma` | `double` | 1−Φ(x/σ) | [cdf/gsl_cdf.h:44](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_gaussian_Pinv` | `double P, double sigma` | `double` | σ·Φ⁻¹(P) | [cdf/gsl_cdf.h:46](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_gaussian_Qinv` | `double Q, double sigma` | `double` | σ·Φ⁻¹(1−Q) | [cdf/gsl_cdf.h:47](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_exponential_P` | `double x, double mu` | `double` | 1−e^(−x/μ) | [cdf/gsl_cdf.h:79](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_exponential_Pinv` | `double P, double mu` | `double` | −μ·log(1−P) | [cdf/gsl_cdf.h:82](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_laplace_P` | `double x, double a` | `double` | Laplace CDF | [cdf/gsl_cdf.h:61](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_cauchy_P` | `double x, double a` | `double` | ½+atan(x/a)/π | [cdf/gsl_cdf.h:55](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_rayleigh_P` | `double x, double sigma` | `double` | 1−e^(−x²/2σ²) | [cdf/gsl_cdf.h:67](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_rayleigh_Pinv` | `double P, double sigma` | `double` | Rayleigh quantile | [cdf/gsl_cdf.h:70](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_lognormal_P` | `double x, double zeta, double sigma` | `double` | Φ((log x−ζ)/σ) | [cdf/gsl_cdf.h:112](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_lognormal_Pinv` | `double P, double zeta, double sigma` | `double` | Lognormal quantile | [cdf/gsl_cdf.h:115](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_gamma_P` | `double x, double a, double b` | `double` | P(a, x/b) regularized incomplete gamma | [cdf/gsl_cdf.h:49](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_gamma_Pinv` | `double P, double a, double b` | `double` | Gamma quantile | [cdf/gsl_cdf.h:52](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_chisq_P` | `double x, double nu` | `double` | χ²(ν) CDF = P(ν/2, x/2) | [cdf/gsl_cdf.h:73](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_chisq_Pinv` | `double P, double nu` | `double` | χ² quantile | [cdf/gsl_cdf.h:76](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_tdist_P` | `double x, double nu` | `double` | Student's t(ν) CDF | [cdf/gsl_cdf.h:88](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_tdist_Pinv` | `double P, double nu` | `double` | Student's t quantile | [cdf/gsl_cdf.h:91](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_fdist_P` | `double x, double nu1, double nu2` | `double` | F(ν1,ν2) CDF | [cdf/gsl_cdf.h:94](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_fdist_Pinv` | `double P, double nu1, double nu2` | `double` | F quantile | [cdf/gsl_cdf.h:97](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_beta_P` | `double x, double a, double b` | `double` | I_x(a,b) regularized incomplete beta | [cdf/gsl_cdf.h:100](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_beta_Pinv` | `double P, double a, double b` | `double` | Beta quantile | [cdf/gsl_cdf.h:103](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_logistic_P` | `double x, double a` | `double` | 1/(1+e^(−x/a)) | [cdf/gsl_cdf.h:142](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_logistic_Pinv` | `double P, double a` | `double` | Logistic quantile | [cdf/gsl_cdf.h:145](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_pareto_P` | `double x, double a, double b` | `double` | 1−(b/x)^a | [cdf/gsl_cdf.h:136](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_pareto_Pinv` | `double P, double a, double b` | `double` | Pareto quantile | [cdf/gsl_cdf.h:139](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_weibull_P` | `double x, double a, double b` | `double` | 1−e^(−(x/a)^b) | [cdf/gsl_cdf.h:130](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_weibull_Pinv` | `double P, double a, double b` | `double` | Weibull quantile | [cdf/gsl_cdf.h:133](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_flat_P` | `double x, double a, double b` | `double` | (x−a)/(b−a) for x∈[a,b] | [cdf/gsl_cdf.h:106](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_flat_Pinv` | `double P, double a, double b` | `double` | Uniform quantile | [cdf/gsl_cdf.h:109](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_poisson_P` | `unsigned int k, double mu` | `double` | Poisson CDF P(X≤k) | [cdf/gsl_cdf.h:151](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_poisson_Q` | `unsigned int k, double mu` | `double` | Poisson tail P(X>k) | [cdf/gsl_cdf.h:152](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_binomial_P` | `unsigned int k, double p, unsigned int n` | `double` | Binomial CDF P(X≤k) | [cdf/gsl_cdf.h:148](reference/gsl/cdf/gsl_cdf.h) | | |
| `gsl_cdf_binomial_Q` | `unsigned int k, double p, unsigned int n` | `double` | Binomial tail P(X>k) | [cdf/gsl_cdf.h:149](reference/gsl/cdf/gsl_cdf.h) | | |

---

## 6. BLAS Level 1 — Vector Operations (`gsl_blas_*`)

Operates on `gsl_vector*`. Sorted: scalar reductions → index queries → copy/swap → arithmetic.

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_blas_dnrm2` | `const gsl_vector* v` | `double` | ‖v‖₂ = √(Σvᵢ²) Euclidean norm | [blas/gsl_blas.h:91](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dasum` | `const gsl_vector* v` | `double` | Σ\|vᵢ\| sum of absolute values | [blas/gsl_blas.h:92](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_idamax` | `const gsl_vector* v` | `size_t` | Index of element with maximum \|vᵢ\| | [blas/gsl_blas.h:100](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_snrm2` | `const gsl_vector_float* v` | `float` | ‖v‖₂ single precision | [blas/gsl_blas.h:89](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_sasum` | `const gsl_vector_float* v` | `float` | Σ\|vᵢ\| single precision | [blas/gsl_blas.h:90](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_isamax` | `const gsl_vector_float* v` | `size_t` | Index of max \|vᵢ\|, single precision | [blas/gsl_blas.h:99](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dznrm2` | `const gsl_vector_complex* v` | `double` | ‖v‖₂ for complex vector | [blas/gsl_blas.h:95](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dzasum` | `const gsl_vector_complex* v` | `double` | Σ(‖Re(vᵢ)‖+‖Im(vᵢ)‖) for complex vector | [blas/gsl_blas.h:96](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_ddot` | `const gsl_vector* x, const gsl_vector* y, double* result` | `int` | result = x·y dot product | [blas/gsl_blas.h:66](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_sdot` | `const gsl_vector_float* x, const gsl_vector_float* y, float* result` | `int` | result = x·y single precision | [blas/gsl_blas.h:61](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zdotu` | `const gsl_vector_complex* x, const gsl_vector_complex* y, gsl_complex* result` | `int` | result = xᵀy complex unconjugated dot | [blas/gsl_blas.h:80](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zdotc` | `const gsl_vector_complex* x, const gsl_vector_complex* y, gsl_complex* result` | `int` | result = x̄ᵀy complex conjugated dot | [blas/gsl_blas.h:84](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dscal` | `double alpha, gsl_vector* v` | `int` | v ←αv | [blas/gsl_blas.h:173](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_sscal` | `float alpha, gsl_vector_float* v` | `int` | v ←αv single | [blas/gsl_blas.h:172](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zscal` | `gsl_complex alpha, gsl_vector_complex* v` | `int` | v ←αv complex | [blas/gsl_blas.h:175](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zdscal` | `double alpha, gsl_vector_complex* v` | `int` | v ←αv complex vector, real scalar | [blas/gsl_blas.h:177](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dcopy` | `const gsl_vector* x, gsl_vector* y` | `int` | y ← x | [blas/gsl_blas.h:118](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_scopy` | `const gsl_vector_float* x, gsl_vector_float* y` | `int` | y ← x single | [blas/gsl_blas.h:108](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zcopy` | `const gsl_vector_complex* x, gsl_vector_complex* y` | `int` | y ← x complex | [blas/gsl_blas.h:138](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dswap` | `gsl_vector* x, gsl_vector* y` | `int` | x ↔ y | [blas/gsl_blas.h:115](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_sswap` | `gsl_vector_float* x, gsl_vector_float* y` | `int` | x ↔ y single | [blas/gsl_blas.h:105](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zswap` | `gsl_vector_complex* x, gsl_vector_complex* y` | `int` | x ↔ y complex | [blas/gsl_blas.h:135](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_daxpy` | `double alpha, const gsl_vector* x, gsl_vector* y` | `int` | y ← αx + y | [blas/gsl_blas.h:121](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_saxpy` | `float alpha, const gsl_vector_float* x, gsl_vector_float* y` | `int` | y ← αx + y single | [blas/gsl_blas.h:111](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zaxpy` | `gsl_complex alpha, const gsl_vector_complex* x, gsl_vector_complex* y` | `int` | y ← αx + y complex | [blas/gsl_blas.h:141](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_drot` | `gsl_vector* x, gsl_vector* y, double c, double s` | `int` | (x,y) ← Givens rotation (c·x+s·y, −s·x+c·y) | [blas/gsl_blas.h:163](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_srot` | `gsl_vector_float* x, gsl_vector_float* y, float c, float s` | `int` | Givens rotation single | [blas/gsl_blas.h:150](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_drotg` | `double* a, double* b, double* c, double* s` | `int` | Compute Givens rotation from a,b | [blas/gsl_blas.h:158](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_srotg` | `float* a, float* b, float* c, float* s` | `int` | Givens rotation single | [blas/gsl_blas.h:146](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_drotm` | `gsl_vector* x, gsl_vector* y, const double P[]` | `int` | Modified Givens rotation | [blas/gsl_blas.h:167](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_drotmg` | `double* d1, double* d2, double* b1, double b2, double P[]` | `int` | Generate modified Givens rotation | [blas/gsl_blas.h:160](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_sdsdot` | `float alpha, const gsl_vector_float* x, const gsl_vector_float* y, float* result` | `int` | result = α + x·y, internally double | [blas/gsl_blas.h:50](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dsdot` | `const gsl_vector_float* x, const gsl_vector_float* y, double* result` | `int` | result = x·y promoted to double | [blas/gsl_blas.h:56](reference/gsl/blas/gsl_blas.h) | | |

---

## 7. BLAS Level 2 — Matrix-Vector Operations (`gsl_blas_*`)

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_blas_dgemv` | `CBLAS_TRANSPOSE_t Trans, double alpha, const gsl_matrix* M, const gsl_vector* x, double beta, gsl_vector* y` | `int` | y ← α·op(M)·x + β·y | [blas/gsl_blas.h:205](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_sgemv` | `CBLAS_TRANSPOSE_t Trans, float alpha, const gsl_matrix_float* M, const gsl_vector_float* x, float beta, gsl_vector_float* y` | `int` | y ← α·op(M)·x + β·y single | [blas/gsl_blas.h:188](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zgemv` | `CBLAS_TRANSPOSE_t Trans, gsl_complex alpha, const gsl_matrix_complex* M, const gsl_vector_complex* x, gsl_complex beta, gsl_vector_complex* y` | `int` | y ← α·op(M)·x + β·y complex | [blas/gsl_blas.h:239](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dtrmv` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, CBLAS_DIAG_t Diag, const gsl_matrix* M, gsl_vector* x` | `int` | x ← op(M)·x, M triangular | [blas/gsl_blas.h:212](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dtrsv` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, CBLAS_DIAG_t Diag, const gsl_matrix* M, gsl_vector* x` | `int` | Solve op(M)·x = x, M triangular | [blas/gsl_blas.h:217](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dsymv` | `CBLAS_UPLO_t Uplo, double alpha, const gsl_matrix* M, const gsl_vector* x, double beta, gsl_vector* y` | `int` | y ← α·M·x + β·y, M symmetric | [blas/gsl_blas.h:282](reference/gsl/blas/gsl_blas.h) | | |
| `cblas_dsbmv` | `CBLAS_UPLO_t Uplo, double alpha, const double* A, const double* x, double beta, double* y` | `void` | Symmetric band matrix-vector | [blas/gsl_cblas.h](reference/gsl/blas/gsl_cblas.h) | | |
| `cblas_dspmv` | `CBLAS_UPLO_t Uplo, double alpha, const double* AP, const double* x, double beta, double* y` | `void` | Symmetric packed matrix-vector | [blas/gsl_cblas.h](reference/gsl/blas/gsl_cblas.h) | | |
| `cblas_dgbmv` | `CBLAS_TRANSPOSE_t Trans, int KL, int KU, double alpha, const double* A, const double* x, double beta, double* y` | `void` | General band matrix-vector | [blas/gsl_cblas.h](reference/gsl/blas/gsl_cblas.h) | | |
| `gsl_blas_dger` | `double alpha, const gsl_vector* x, const gsl_vector* y, gsl_matrix* M` | `int` | M ← M + α·x·yᵀ rank-1 update | [blas/gsl_blas.h:288](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dsyr` | `CBLAS_UPLO_t Uplo, double alpha, const gsl_vector* x, gsl_matrix* M` | `int` | M ← M + α·x·xᵀ symmetric rank-1 | [blas/gsl_blas.h:293](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dsyr2` | `CBLAS_UPLO_t Uplo, double alpha, const gsl_vector* x, const gsl_vector* y, gsl_matrix* M` | `int` | M ← M + α(x·yᵀ + y·xᵀ) rank-2 | [blas/gsl_blas.h:298](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zher` | `CBLAS_UPLO_t Uplo, double alpha, const gsl_vector_complex* x, gsl_matrix_complex* M` | `int` | M ← M + α·x·x̄ᵀ Hermitian rank-1 | [blas/gsl_blas.h:353](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zher2` | `CBLAS_UPLO_t Uplo, gsl_complex alpha, const gsl_vector_complex* x, const gsl_vector_complex* y, gsl_matrix_complex* M` | `int` | Hermitian rank-2 update | [blas/gsl_blas.h:358](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zgeru` | `gsl_complex alpha, const gsl_vector_complex* x, const gsl_vector_complex* y, gsl_matrix_complex* M` | `int` | M ← M + α·x·yᵀ complex unconjugated | [blas/gsl_blas.h:343](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zgerc` | `gsl_complex alpha, const gsl_vector_complex* x, const gsl_vector_complex* y, gsl_matrix_complex* M` | `int` | M ← M + α·x·ȳᵀ complex conjugated | [blas/gsl_blas.h:348](reference/gsl/blas/gsl_blas.h) | | |

---

## 8. BLAS Level 3 — Matrix-Matrix Operations (`gsl_blas_*`)

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_blas_dgemm` | `CBLAS_TRANSPOSE_t TransA, CBLAS_TRANSPOSE_t TransB, double alpha, const gsl_matrix* A, const gsl_matrix* B, double beta, gsl_matrix* C` | `int` | C ← α·op(A)·op(B) + β·C | [blas/gsl_blas.h:415](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_sgemm` | `CBLAS_TRANSPOSE_t TransA, CBLAS_TRANSPOSE_t TransB, float alpha, const gsl_matrix_float* A, const gsl_matrix_float* B, float beta, gsl_matrix_float* C` | `int` | dgemm single precision | [blas/gsl_blas.h:373](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zgemm` | `CBLAS_TRANSPOSE_t TransA, CBLAS_TRANSPOSE_t TransB, gsl_complex alpha, const gsl_matrix_complex* A, const gsl_matrix_complex* B, gsl_complex beta, gsl_matrix_complex* C` | `int` | dgemm complex | [blas/gsl_blas.h:505](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dsymm` | `CBLAS_SIDE_t Side, CBLAS_UPLO_t Uplo, double alpha, const gsl_matrix* A, const gsl_matrix* B, double beta, gsl_matrix* C` | `int` | C ← α·A·B + β·C, A symmetric | [blas/gsl_blas.h:423](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zsymm` | `CBLAS_SIDE_t Side, CBLAS_UPLO_t Uplo, gsl_complex alpha, const gsl_matrix_complex* A, const gsl_matrix_complex* B, gsl_complex beta, gsl_matrix_complex* C` | `int` | dsymm complex | [blas/gsl_blas.h:513](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zhemm` | `CBLAS_SIDE_t Side, CBLAS_UPLO_t Uplo, gsl_complex alpha, const gsl_matrix_complex* A, const gsl_matrix_complex* B, gsl_complex beta, gsl_matrix_complex* C` | `int` | C ← α·A·B + β·C, A Hermitian | [blas/gsl_blas.h:576](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dtrmm` | `CBLAS_SIDE_t Side, CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, CBLAS_DIAG_t Diag, double alpha, const gsl_matrix* A, gsl_matrix* B` | `int` | B ← α·op(A)·B, A triangular | [blas/gsl_blas.h:446](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dtrsm` | `CBLAS_SIDE_t Side, CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, CBLAS_DIAG_t Diag, double alpha, const gsl_matrix* A, gsl_matrix* B` | `int` | Solve op(A)·X = α·B, A triangular | [blas/gsl_blas.h:453](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_ztrsm` | `CBLAS_SIDE_t Side, CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, CBLAS_DIAG_t Diag, gsl_complex alpha, const gsl_matrix_complex* A, gsl_matrix_complex* B` | `int` | dtrsm complex | [blas/gsl_blas.h:543](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dsyrk` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, double alpha, const gsl_matrix* A, double beta, gsl_matrix* C` | `int` | C ← α·A·Aᵀ + β·C symmetric rank-k | [blas/gsl_blas.h:431](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zsyrk` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, gsl_complex alpha, const gsl_matrix_complex* A, gsl_complex beta, gsl_matrix_complex* C` | `int` | dsyrk complex | [blas/gsl_blas.h:521](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zherk` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, double alpha, const gsl_matrix_complex* A, double beta, gsl_matrix_complex* C` | `int` | C ← α·A·Aᴴ + β·C Hermitian rank-k | [blas/gsl_blas.h:584](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_dsyr2k` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, double alpha, const gsl_matrix* A, const gsl_matrix* B, double beta, gsl_matrix* C` | `int` | C ← α(A·Bᵀ+B·Aᵀ) + β·C rank-2k | [blas/gsl_blas.h:438](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zsyr2k` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, gsl_complex alpha, const gsl_matrix_complex* A, const gsl_matrix_complex* B, gsl_complex beta, gsl_matrix_complex* C` | `int` | dsyr2k complex | [blas/gsl_blas.h:528](reference/gsl/blas/gsl_blas.h) | | |
| `gsl_blas_zher2k` | `CBLAS_UPLO_t Uplo, CBLAS_TRANSPOSE_t Trans, gsl_complex alpha, const gsl_matrix_complex* A, const gsl_matrix_complex* B, double beta, gsl_matrix_complex* C` | `int` | Hermitian rank-2k update | [blas/gsl_blas.h:591](reference/gsl/blas/gsl_blas.h) | | |

---

## 9. Linear Algebra Decompositions (`gsl_linalg_*`)

Sorted: in-place factorizations → solvers using that factorization → multi-output decompositions.

### 9a. Cholesky (symmetric positive definite)

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_linalg_cholesky_decomp` | `gsl_matrix* M` | `int` | M ← L·Lᵀ in-place, L in lower triangle | [linalg/gsl_linalg.h:605](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_cholesky_solve` | `const gsl_matrix* L, const gsl_vector* b, gsl_vector* x` | `int` | Solve L·Lᵀ·x = b | [linalg/gsl_linalg.h:608](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_cholesky_svx` | `const gsl_matrix* L, gsl_vector* x` | `int` | In-place solve: x ← (L·Lᵀ)⁻¹x | [linalg/gsl_linalg.h:615](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_cholesky_invert` | `gsl_matrix* L` | `int` | M ← M⁻¹ in-place | [linalg/gsl_linalg.h:620](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_complex_cholesky_decomp` | `gsl_matrix_complex* M` | `int` | Cholesky for Hermitian positive definite | [linalg/gsl_linalg.h:650](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_complex_cholesky_solve` | `const gsl_matrix_complex* L, const gsl_vector_complex* b, gsl_vector_complex* x` | `int` | Solve complex Cholesky system | [linalg/gsl_linalg.h:652](reference/gsl/linalg/gsl_linalg.h) | | |

### 9b. LU Decomposition

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_linalg_LU_decomp` | `gsl_matrix* M, gsl_permutation* P, int* signum` | `int` | M ← P·L·U in-place; signum = ±1 (permutation sign) | [linalg/gsl_linalg.h:210](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LU_solve` | `const gsl_matrix* LU, const gsl_permutation* P, const gsl_vector* b, gsl_vector* x` | `int` | Solve L·U·x = P·b | [linalg/gsl_linalg.h:212](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LU_svx` | `const gsl_matrix* LU, const gsl_permutation* P, gsl_vector* x` | `int` | In-place solve: x ← (LU)⁻¹x | [linalg/gsl_linalg.h:217](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LU_det` | `gsl_matrix* LU, int signum` | `double` | det(A) = signum·Π(LUᵢᵢ) | [linalg/gsl_linalg.h:233](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LU_lndet` | `gsl_matrix* LU` | `double` | log\|det(A)\| | [linalg/gsl_linalg.h:234](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LU_sgndet` | `gsl_matrix* LU, int signum` | `int` | Sign of det(A) | [linalg/gsl_linalg.h:235](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LU_invert` | `const gsl_matrix* LU, const gsl_permutation* P, gsl_matrix* Ainv` | `int` | Ainv ← A⁻¹ | [linalg/gsl_linalg.h:228](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LU_refine` | `const gsl_matrix* A, const gsl_matrix* LU, const gsl_permutation* P, const gsl_vector* b, gsl_vector* x, gsl_vector* work` | `int` | Iterative refinement of LU solution | [linalg/gsl_linalg.h:221](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_complex_LU_decomp` | `gsl_matrix_complex* M, gsl_permutation* P, int* signum` | `int` | LU for complex matrix | [linalg/gsl_linalg.h:252](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_complex_LU_solve` | `const gsl_matrix_complex* LU, const gsl_permutation* P, const gsl_vector_complex* b, gsl_vector_complex* x` | `int` | Solve complex LU system | [linalg/gsl_linalg.h:256](reference/gsl/linalg/gsl_linalg.h) | | |

### 9c. QR Decomposition

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_linalg_QR_decomp` | `gsl_matrix* M, gsl_vector* tau` | `int` | M ← Householder QR; R in upper triangle, reflectors in lower | [linalg/gsl_linalg.h:287](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_QR_solve` | `const gsl_matrix* QR, const gsl_vector* tau, const gsl_vector* b, gsl_vector* x` | `int` | Solve A·x = b using QR factorization | [linalg/gsl_linalg.h:293](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_QR_svx` | `const gsl_matrix* QR, const gsl_vector* tau, gsl_vector* x` | `int` | In-place QR solve | [linalg/gsl_linalg.h:297](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_QR_lssolve` | `const gsl_matrix* QR, const gsl_vector* tau, const gsl_vector* b, gsl_vector* x, gsl_vector* residual` | `int` | Least-squares solution for overdetermined system | [linalg/gsl_linalg.h:299](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_QR_Rsolve` | `const gsl_matrix* QR, const gsl_vector* b, gsl_vector* x` | `int` | Solve upper-triangular R·x = b only | [linalg/gsl_linalg.h:310](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_QR_unpack` | `const gsl_matrix* QR, const gsl_vector* tau, gsl_matrix* Q, gsl_matrix* R` | `int` | Extract explicit Q and R matrices | [linalg/gsl_linalg.h:328](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_QR_update` | `gsl_matrix* Q, gsl_matrix* R, gsl_vector* w, const gsl_vector* v` | `int` | Rank-1 update of QR: factor A+w·vᵀ | [linalg/gsl_linalg.h:314](reference/gsl/linalg/gsl_linalg.h) | | |

### 9d. Singular Value Decomposition

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_linalg_SV_decomp` | `gsl_matrix* A, gsl_matrix* V, gsl_vector* S, gsl_vector* work` | `int` | A ← U (in-place); also writes V, singular values S | [linalg/gsl_linalg.h:162](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_SV_decomp_mod` | `gsl_matrix* A, gsl_matrix* X, gsl_matrix* V, gsl_vector* S, gsl_vector* work` | `int` | Modified Golub-Reinsch, better for m≫n | [linalg/gsl_linalg.h:168](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_SV_decomp_jacobi` | `gsl_matrix* A, gsl_matrix* V, gsl_vector* S` | `int` | One-sided Jacobi, more accurate for ill-conditioned A | [linalg/gsl_linalg.h:174](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_SV_solve` | `const gsl_matrix* U, const gsl_matrix* V, const gsl_vector* S, const gsl_vector* b, gsl_vector* x` | `int` | Least-squares via SVD: x = V·diag(1/Sᵢ)·Uᵀ·b | [linalg/gsl_linalg.h:179](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_SV_leverage` | `const gsl_matrix* U, gsl_vector* h` | `int` | Statistical leverage values hᵢ = Uᵢᵢ² | [linalg/gsl_linalg.h:204](reference/gsl/linalg/gsl_linalg.h) | | |

### 9e. Tridiagonal Systems

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_linalg_solve_tridiag` | `const gsl_vector* diag, const gsl_vector* above, const gsl_vector* below, const gsl_vector* rhs, gsl_vector* x` | `int` | Solve tridiagonal system (Thomas algorithm) | [linalg/gsl_linalg.h:834](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_solve_symm_tridiag` | `const gsl_vector* diag, const gsl_vector* offdiag, const gsl_vector* rhs, gsl_vector* x` | `int` | Symmetric tridiagonal system | [linalg/gsl_linalg.h:819](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_solve_cyc_tridiag` | `const gsl_vector* diag, const gsl_vector* above, const gsl_vector* below, const gsl_vector* rhs, gsl_vector* x` | `int` | Cyclic tridiagonal (wraps around) | [linalg/gsl_linalg.h:868](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_solve_symm_cyc_tridiag` | `const gsl_vector* diag, const gsl_vector* offdiag, const gsl_vector* rhs, gsl_vector* x` | `int` | Symmetric cyclic tridiagonal | [linalg/gsl_linalg.h:852](reference/gsl/linalg/gsl_linalg.h) | | |

### 9f. Transformations and Other

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_linalg_householder_transform` | `gsl_vector* v` | `double` | Compute H=I−τvvᵀ in-place; returns τ | [linalg/gsl_linalg.h:93](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_householder_hm` | `double tau, const gsl_vector* v, gsl_matrix* M` | `int` | M ← H·M apply Householder from left | [linalg/gsl_linalg.h:97](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_householder_mh` | `double tau, const gsl_vector* v, gsl_matrix* M` | `int` | M ← M·H apply from right | [linalg/gsl_linalg.h:101](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_householder_hv` | `double tau, const gsl_vector* v, gsl_vector* w` | `int` | w ← H·w apply to vector | [linalg/gsl_linalg.h:105](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_matmult` | `const gsl_matrix* A, const gsl_matrix* B, gsl_matrix* C` | `int` | C = A·B | [linalg/gsl_linalg.h:59](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_matmult_mod` | `const gsl_matrix* A, gsl_linalg_matrix_mod_t modA, const gsl_matrix* B, gsl_linalg_matrix_mod_t modB, gsl_matrix* C` | `int` | C = op(A)·op(B), op∈{none,transpose,conj} | [linalg/gsl_linalg.h:70](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_exponential_ss` | `const gsl_matrix* A, gsl_matrix* eA, gsl_mode_t mode` | `int` | eA = exp(A) via scaling-and-squaring + Padé | [linalg/gsl_linalg.h:84](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_bidiag_decomp` | `gsl_matrix* M, gsl_vector* tau_U, gsl_vector* tau_V` | `int` | M ← bidiagonal form for SVD prep | [linalg/gsl_linalg.h:877](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_bidiag_unpack` | `const gsl_matrix* M, const gsl_vector* tau_U, gsl_matrix* U, const gsl_vector* tau_V, gsl_matrix* V, gsl_vector* diag, gsl_vector* superdiag` | `int` | Extract U,V from bidiagonal decomp | [linalg/gsl_linalg.h:881](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_COD_decomp` | `gsl_matrix* M, gsl_vector* tau_Q, gsl_permutation* P, gsl_vector* tau_Z, size_t* rank, gsl_vector* work` | `int` | Complete orthogonal decomp with rank detection | [linalg/gsl_linalg.h:500](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_LQ_decomp` | `gsl_matrix* M, gsl_vector* tau` | `int` | LQ decomposition M = L·Q | [linalg/gsl_linalg.h:524](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_ldlt_decomp` | `gsl_matrix* M` | `int` | M ← L·D·Lᵀ for symmetric indefinite M | [linalg/gsl_linalg.h:751](reference/gsl/linalg/gsl_linalg.h) | | |
| `gsl_linalg_ldlt_solve` | `const gsl_matrix* LDLT, const gsl_permutation* P, const gsl_vector* b, gsl_vector* x` | `int` | Solve L·D·Lᵀ·x = b | [linalg/gsl_linalg.h:753](reference/gsl/linalg/gsl_linalg.h) | | |

---

## 10. FFT (`gsl_fft_*`)

Sorted: simplest in-place radix-2 → real FFT → wavetable-based mixed-radix.

| Function | Parameters | Returns | Description | Source | Impl | GPU Equiv |
|----------|------------|---------|-------------|--------|------|-----------|
| `gsl_fft_complex_radix2_forward` | `gsl_complex_packed_array data, size_t stride, size_t n` | `int` | In-place forward FFT, n must be power of 2 | [fft/gsl_fft_complex.h:44](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_radix2_backward` | `gsl_complex_packed_array data, size_t stride, size_t n` | `int` | Backward (unnormalized) FFT | [fft/gsl_fft_complex.h:48](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_radix2_inverse` | `gsl_complex_packed_array data, size_t stride, size_t n` | `int` | Inverse FFT, normalized by 1/n | [fft/gsl_fft_complex.h:52](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_radix2_transform` | `gsl_complex_packed_array data, size_t stride, size_t n, gsl_fft_direction sign` | `int` | FFT with explicit sign=FORWARD or BACKWARD | [fft/gsl_fft_complex.h:56](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_radix2_dif_forward` | `gsl_complex_packed_array data, size_t stride, size_t n` | `int` | DIF variant — decimation-in-frequency | [fft/gsl_fft_complex.h:61](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_radix2_dif_backward` | `gsl_complex_packed_array data, size_t stride, size_t n` | `int` | DIF backward | [fft/gsl_fft_complex.h:65](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_radix2_dif_inverse` | `gsl_complex_packed_array data, size_t stride, size_t n` | `int` | DIF inverse | [fft/gsl_fft_complex.h:69](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_real_radix2_forward` | `double* data, size_t stride, size_t n` | `int` | Real FFT radix-2; output is half-complex packed | [fft/gsl_fft_real.h](reference/gsl/fft/gsl_fft_real.h) | | |
| `gsl_fft_halfcomplex_radix2_backward` | `double* data, size_t stride, size_t n` | `int` | Reconstruct real signal from half-complex | [fft/gsl_fft_halfcomplex.h](reference/gsl/fft/gsl_fft_halfcomplex.h) | | |
| `gsl_fft_halfcomplex_radix2_inverse` | `double* data, size_t stride, size_t n` | `int` | Normalized reconstruction | [fft/gsl_fft_halfcomplex.h](reference/gsl/fft/gsl_fft_halfcomplex.h) | | |
| `gsl_fft_real_unpack` | `const double* real_input, gsl_complex_packed_array complex_output, size_t stride, size_t n` | `int` | Expand real half-complex to full complex format | [fft/gsl_fft_real.h](reference/gsl/fft/gsl_fft_real.h) | | |
| `gsl_fft_halfcomplex_unpack` | `const double* halfcomplex_input, gsl_complex_packed_array complex_output, size_t stride, size_t n` | `int` | Expand half-complex to full complex format | [fft/gsl_fft_halfcomplex.h](reference/gsl/fft/gsl_fft_halfcomplex.h) | | |
| `gsl_fft_complex_forward` | `gsl_complex_packed_array data, size_t stride, size_t n, const gsl_fft_complex_wavetable* wavetable, gsl_fft_complex_workspace* work` | `int` | Mixed-radix forward FFT (arbitrary n) | [fft/gsl_fft_complex.h:110](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_backward` | `gsl_complex_packed_array data, size_t stride, size_t n, const gsl_fft_complex_wavetable* wavetable, gsl_fft_complex_workspace* work` | `int` | Mixed-radix backward FFT | [fft/gsl_fft_complex.h:116](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_inverse` | `gsl_complex_packed_array data, size_t stride, size_t n, const gsl_fft_complex_wavetable* wavetable, gsl_fft_complex_workspace* work` | `int` | Mixed-radix inverse FFT | [fft/gsl_fft_complex.h:122](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_complex_transform` | `gsl_complex_packed_array data, size_t stride, size_t n, const gsl_fft_complex_wavetable* wavetable, gsl_fft_complex_workspace* work, gsl_fft_direction sign` | `int` | Mixed-radix FFT with explicit sign | [fft/gsl_fft_complex.h:128](reference/gsl/fft/gsl_fft_complex.h) | | |
| `gsl_fft_real_forward` | `double* data, size_t stride, size_t n, const gsl_fft_real_wavetable* wavetable, gsl_fft_real_workspace* work` | `int` | Mixed-radix real FFT | [fft/gsl_fft_real.h](reference/gsl/fft/gsl_fft_real.h) | | |
| `gsl_fft_halfcomplex_backward` | `double* data, size_t stride, size_t n, const gsl_fft_halfcomplex_wavetable* wavetable, gsl_fft_real_workspace* work` | `int` | Mixed-radix reconstruct real | [fft/gsl_fft_halfcomplex.h](reference/gsl/fft/gsl_fft_halfcomplex.h) | | |
| `gsl_fft_halfcomplex_inverse` | `double* data, size_t stride, size_t n, const gsl_fft_halfcomplex_wavetable* wavetable, gsl_fft_real_workspace* work` | `int` | Mixed-radix normalized reconstruct | [fft/gsl_fft_halfcomplex.h](reference/gsl/fft/gsl_fft_halfcomplex.h) | | |
