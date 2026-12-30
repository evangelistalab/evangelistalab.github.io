// Exchange-correlation functionals, spin-polarized. The variables are the densities rho_a
// and rho_b, their gradients in s_st = grad rho_s . grad rho_t, and the kinetic energy
// densities tau_s = 1/2 sum_i |grad psi_i|^2.
//
// Every piece adds its energy density and derivatives by these variables, times a weight,
// to o. The older ones have first derivatives by hand, and the others from dual numbers.
// Second derivatives come from running the same code on dual numbers.

static const double TINY = 1e-14;
static const int VARIABLES = 7;                     // rho_a, rho_b, s_aa, s_ab, s_bb, tau_a, tau_b

// A number with its derivatives by N variables. T can itself be such a number.
template <class T, int N> struct Dual {
    T v, d[N];
    Dual() {}
    Dual(double x) : v(x) { for (int i = 0; i < N; i++) d[i] = T(0.0); }
};
#define DUAL template <class T, int N> static inline Dual<T, N>
#define EACH(of) Dual<T, N> r; for (int i = 0; i < N; i++) r.d[i] = of
DUAL chain(const Dual<T, N> &a, const T &v, const T &dv) { EACH(dv * a.d[i]); r.v = v; return r; }
DUAL operator+(const Dual<T, N> &a, const Dual<T, N> &b) { EACH(a.d[i] + b.d[i]); r.v = a.v + b.v; return r; }
DUAL operator-(const Dual<T, N> &a, const Dual<T, N> &b) { EACH(a.d[i] - b.d[i]); r.v = a.v - b.v; return r; }
DUAL operator-(const Dual<T, N> &a) { EACH(-a.d[i]); r.v = -a.v; return r; }
DUAL operator*(const Dual<T, N> &a, const Dual<T, N> &b) { EACH(a.d[i] * b.v + a.v * b.d[i]); r.v = a.v * b.v; return r; }
DUAL operator/(const Dual<T, N> &a, const Dual<T, N> &b) { T q = 1 / b.v, v = a.v * q; EACH((a.d[i] - v * b.d[i]) * q); r.v = v; return r; }
DUAL operator+(const Dual<T, N> &a, double b) { Dual<T, N> r = a; r.v = a.v + b; return r; }
DUAL operator-(const Dual<T, N> &a, double b) { Dual<T, N> r = a; r.v = a.v - b; return r; }
DUAL operator*(const Dual<T, N> &a, double b) { EACH(a.d[i] * b); r.v = a.v * b; return r; }
DUAL operator/(const Dual<T, N> &a, double b) { return a * (1 / b); }
DUAL operator+(double a, const Dual<T, N> &b) { return b + a; }
DUAL operator-(double a, const Dual<T, N> &b) { return -b + a; }
DUAL operator*(double a, const Dual<T, N> &b) { return b * a; }
DUAL operator/(double a, const Dual<T, N> &b) { T v = a / b.v; return chain(b, v, -(v / b.v)); }
#undef EACH
static inline double value(double a) { return a; }
template <class T, int N> static inline double value(const Dual<T, N> &a) { return value(a.v); }
DUAL sqrt(const Dual<T, N> &a) { T s = sqrt(a.v); return chain(a, s, value(s) > 0 ? 0.5 / s : T(0.0)); }
DUAL cbrt(const Dual<T, N> &a) { T s = cbrt(a.v); return chain(a, s, value(s) != 0 ? 1 / (3 * s * s) : T(0.0)); }
DUAL exp(const Dual<T, N> &a) { T s = exp(a.v); return chain(a, s, s); }
DUAL log(const Dual<T, N> &a) { return chain(a, log(a.v), 1 / a.v); }
DUAL atan(const Dual<T, N> &a) { return chain(a, atan(a.v), 1 / (1 + a.v * a.v)); }
DUAL asinh(const Dual<T, N> &a) { return chain(a, asinh(a.v), 1 / sqrt(1 + a.v * a.v)); }
DUAL erf(const Dual<T, N> &a) { return chain(a, erf(a.v), 2 / ::sqrt(PI) * exp(-(a.v * a.v))); }
#undef DUAL
template <int N, class T> static inline Dual<T, N> variable(const T &x, int k) { Dual<T, N> r(0.0); r.v = x; r.d[k] = T(1.0); return r; }

template <class T> static inline T pow2(const T &x) { return x * x; }
template <class T> static inline T pow3(const T &x) { return x * x * x; }
template <class T> static inline T pow4(const T &x) { return pow2(x * x); }
template <class T> static inline T atLeast(const T &x, double m) { return value(x) > m ? x : T(m); }

template <class T> struct In { T ra, rb, saa, sab, sbb, ta, tb; };
template <class T> struct Out { T e, va, vb, saa, sab, sbb, ta, tb; };

static const double T43 = 2 * ::cbrt(2.0) - 2;
static const double FZZ = 8 / (9 * T43);            // f''(0)
template <class T> static T fzeta(const T &z) { return (pow4(cbrt(1 + z)) + pow4(cbrt(1 - z)) - 2) / T43; }
template <class T> static T dfzeta(const T &z) { return 4.0 / 3 * (cbrt(1 + z) - cbrt(1 - z)) / T43; }

// ---------------------------------------------------------------- exchange

static const double CX = 1.5 * ::cbrt(3 / (4 * PI));    // e = -CX rho_s^(4/3) for each spin

template <class T> static void slater(double w, const In<T> &i, Out<T> &o) {
    T ca = cbrt(i.ra), cb = cbrt(i.rb);
    o.e = o.e - w * CX * (i.ra * ca + i.rb * cb);
    o.va = o.va - w * CX * 4 / 3 * ca;
    o.vb = o.vb - w * CX * 4 / 3 * cb;
}

// Becke 1988 (including Slater exchange): energy density and derivatives for one spin
template <class T> static void becke88(const T &r, const T &s0, T &e, T &dr, T &ds) {
    const double beta = 0.0042;
    T r13 = cbrt(r), r43 = r * r13;
    T s = atLeast(s0, 1e-20 * pow2(value(r43)));
    T x = sqrt(s) / r43, ash = asinh(x);
    T D = 1 + 6 * beta * x * ash, dD = 6 * beta * (ash + x / sqrt(1 + x * x));
    T G = CX + beta * x * x / D, dGx = beta * (2 * D - x * dD) / (D * D);    // G'(x)/x
    e = -(r43 * G);
    dr = -4.0 / 3 * r13 * (G - x * x * dGx);
    ds = -(dGx / (2 * r43));
}

// Perdew-Burke-Ernzerhof exchange
template <class T> static void pbeX(const T &r, const T &s, T &e, T &dr, T &ds) {
    const double kappa = 0.804, mu = 0.2195149727645171;
    static const double S2 = 1 / (pow2(::cbrt(3 * PI * PI)) * 4 * ::cbrt(4.0));
    T r13 = cbrt(r), r43 = r * r13, s2 = S2 * s / (r43 * r43);
    T d = 1 + mu / kappa * s2, Fx = 1 + kappa - kappa / d, dF = mu / (d * d);
    e = -CX * r43 * Fx;
    dr = -4.0 / 3 * CX * r13 * (Fx - 2 * s2 * dF);
    ds = -CX * S2 * dF / r43;
}

template <class T, class F> static void bySpin(double w, const In<T> &i, Out<T> &o, F one) {
    T e, dr, ds;
    if (value(i.ra) > TINY) { one(i.ra, i.saa, e, dr, ds); o.e = o.e + w * e; o.va = o.va + w * dr; o.saa = o.saa + w * ds; }
    if (value(i.rb) > TINY) { one(i.rb, i.sbb, e, dr, ds); o.e = o.e + w * e; o.vb = o.vb + w * dr; o.sbb = o.sbb + w * ds; }
}

// ---------------------------------------------------------------- local correlation

template <class T> struct Electron { T e, d; };     // energy per electron, derivative by rs

template <class T> static Electron<T> vwnFit(const T &rs, double A, double x0, double b, double c) {
    double X0 = x0 * x0 + b * x0 + c, Q = ::sqrt(4 * c - b * b), k = b * x0 / X0;
    T x = sqrt(rs), X = x * x + b * x + c, at = atan(Q / (2 * x + b));
    T e = A * (log(x * x / X) + 2 * b / Q * at - k * (log(pow2(x - x0) / X) + 2 * (b + 2 * x0) / Q * at));
    T de = A * (2 / x - (2 * x + 2 * b) / X - k * (2 / (x - x0) - (2 * x + 2 * b + 2 * x0) / X));
    return {e, de / (2 * x)};
}

template <class T> static Electron<T> pwFit(const T &rs, double A, double a1, double b1, double b2, double b3, double b4) {
    T x = sqrt(rs), q = 2 * A * x * (b1 + x * (b2 + x * (b3 + x * b4)));
    T dq = A * (b1 / x + 2 * b2 + 3 * b3 * x + 4 * b4 * rs), l = log(1 + 1 / q);
    return {-2 * A * (1 + a1 * rs) * l, -2 * A * a1 * l + 2 * A * (1 + a1 * rs) * dq / (q * q + q)};
}

template <class T> struct Local { T e, drs, dz; };

// Between unpolarized p and polarized f, with the spin stiffness a
template <class T> static Local<T> interpolate(const Electron<T> &p, const Electron<T> &f, const Electron<T> &a, const T &z) {
    T fz = fzeta(z), df = dfzeta(z), z3 = z * z * z, z4 = z3 * z, g = fz / FZZ * (1 - z4);
    return {p.e + a.e * g + (f.e - p.e) * fz * z4, p.d + a.d * g + (f.d - p.d) * fz * z4,
        a.e / FZZ * (df * (1 - z4) - 4 * z3 * fz) + (f.e - p.e) * (df * z4 + 4 * z3 * fz)};
}

template <class T> static Local<T> vwn5(const T &rs, const T &z) {
    return interpolate(vwnFit(rs, 0.0310907, -0.10498, 3.72744, 12.9352), vwnFit(rs, 0.01554535, -0.32500, 7.06042, 18.0578),
        vwnFit(rs, -1 / (6 * PI * PI), -0.0047584, 1.13107, 13.0045), z);
}

// The RPA fit used in B3LYP
template <class T> static Local<T> vwnRPA(const T &rs, const T &z) {
    Electron<T> p = vwnFit(rs, 0.0310907, -0.409286, 13.0720, 42.7198), f = vwnFit(rs, 0.01554535, -0.743294, 20.1231, 101.578);
    T fz = fzeta(z);
    return {p.e + (f.e - p.e) * fz, p.d + (f.d - p.d) * fz, (f.e - p.e) * dfzeta(z)};
}

template <class T> static Local<T> pw92(const T &rs, const T &z) {
    Electron<T> a = pwFit(rs, 0.0168869, 0.11125, 10.357, 3.6231, 0.88026, 0.49671);
    return interpolate(pwFit(rs, 0.0310907, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294),
        pwFit(rs, 0.01554535, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517), Electron<T>{-a.e, -a.d}, z);
}

// The same with constants rounded as in the paper, which the functionals that go back to
// B97 use: energy per electron, and for electrons of one spin only
template <class T> static T pw92Same(const T &rs) { return pwFit(rs, 0.015545, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517).e; }
template <class T> static T pw92Rounded(const T &rs, const T &z) {
    Electron<T> a = pwFit(rs, 0.016887, 0.11125, 10.357, 3.6231, 0.88026, 0.49671);
    return interpolate(pwFit(rs, 0.031091, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294), Electron<T>{pw92Same(rs), T(0)}, Electron<T>{-a.e, -a.d}, z).e;
}

static const double RS = ::cbrt(3 / (4 * PI));
template <class T, class F> static void local(double w, const In<T> &i, Out<T> &o, F eps) {
    T r = i.ra + i.rb, z = (i.ra - i.rb) / r, rs = RS / cbrt(r);
    Local<T> l = eps(rs, z);
    T common = l.e - rs / 3 * l.drs;
    o.e = o.e + w * r * l.e;
    o.va = o.va + w * (common + (1 - z) * l.dz);
    o.vb = o.vb + w * (common - (1 + z) * l.dz);
}

// ---------------------------------------------------------------- gradient-corrected correlation

// A polarization of all electrons, where some derivatives diverge, slightly reduced
template <class T> static T notQuite(const T &z) {
    const double most = 1 - 1e-12;
    return value(z) > most ? T(most) : value(z) < -most ? T(-most) : z;
}

template <class T> static void pbeC(double w, const In<T> &i, Out<T> &o) {
    const double beta = 0.06672455060314922;
    static const double gamma = (1 - ::log(2.0)) / (PI * PI), b = beta / gamma;
    T r = i.ra + i.rb, z = (i.ra - i.rb) / r, rs = RS / cbrt(r);
    z = notQuite(z);
    Local<T> l = pw92(rs, z);
    T c1 = cbrt(1 + z), c2 = cbrt(1 - z), phi = (c1 * c1 + c2 * c2) / 2, dphi = (1 / c1 - 1 / c2) / 3;
    T g3 = gamma * pow3(phi), uSigma = PI / (16 * phi * phi * cbrt(3 * PI * PI * r) * r * r);
    T u = uSigma * (i.saa + 2 * i.sab + i.sbb);                 // t^2
    T ex = exp(-(l.e / g3)), A = b / (ex - 1), y = A * u, den = 1 + y + y * y;
    T g = (1 + y) / den, dg = -((2 * y + y * y) / (den * den)), arg = 1 + b * u * g;
    T H = g3 * log(arg), Hu = g3 * b * (g + y * dg) / arg, HA = g3 * b * u * u * dg / arg;
    T Heps = HA * b * ex / (pow2(ex - 1) * g3);
    T Hphi = 3 * H / phi - 2 * Hu * u / phi - 3 * Heps * l.e / phi;
    T dRho = -(rs / 3 * l.drs * (1 + Heps)) - 7.0 / 3 * u * Hu;      // rho d/drho at fixed zeta
    T dZeta = l.dz * (1 + Heps) + Hphi * dphi;
    o.e = o.e + w * r * (l.e + H);
    o.va = o.va + w * (l.e + H + dRho + (1 - z) * dZeta);
    o.vb = o.vb + w * (l.e + H + dRho - (1 + z) * dZeta);
    T s = w * r * Hu * uSigma;
    o.saa = o.saa + s;
    o.sab = o.sab + 2 * s;
    o.sbb = o.sbb + s;
}

// Lee-Yang-Parr correlation in the form without second derivatives
// (Miehlich, Savin, Stoll and Preuss, 1989)
template <class T> static void lyp(double w, const In<T> &i, Out<T> &o) {
    const double LA = 0.04918, LB = 0.132, LC = 0.2533, LD = 0.349;
    static const double CF = 8 * ::cbrt(4.0) * 0.3 * pow2(::cbrt(3 * PI * PI));
    const T &ra = i.ra, &rb = i.rb, &saa = i.saa, &sbb = i.sbb;
    T r = ra + rb, i13 = 1 / cbrt(r), den = 1 / (1 + LD * i13);
    T om = exp(-LC * i13) * den * pow4(i13 * i13) * pow3(i13);
    T de = LC * i13 + LD * i13 * den;
    T dom = -(om * i13 / (3 * r) * (11 / i13 - LC - LD * den));
    T dde = (LD * LD * i13 * i13 * den * den / r - de / r) / 3;
    T s = saa + 2 * i.sab + sbb, ab = ra * rb;
    T ca = cbrt(ra), cb = cbrt(rb), a53 = pow4(ca) * ca, b53 = pow4(cb) * cb;
    T mix = (ra * saa + rb * sbb) / r;
    T t = CF * (a53 * ra + b53 * rb) + (47 - 7 * de) / 18 * s - (45 - de) / 18 * (saa + sbb) - (de - 11) / 9 * mix;
    T r2 = 2.0 / 3 * r * r;
    T B = ab * t - r2 * s + (r2 - ra * ra) * sbb + (r2 - rb * rb) * saa;
    T first = -4 * LA * den * ab / r;
    o.e = o.e + w * (first - LA * LB * om * B);

    T Tde = -7.0 / 18 * s + (saa + sbb) / 18 - mix / 9;
    T dTa = CF * 8 / 3 * a53 - (de - 11) / 9 * (saa - mix) / r + Tde * dde;
    T dTb = CF * 8 / 3 * b53 - (de - 11) / 9 * (sbb - mix) / r + Tde * dde;
    T grad = 4.0 / 3 * r * (saa + sbb - s);
    T dBa = rb * t + ab * dTa + grad - 2 * ra * sbb;
    T dBb = ra * t + ab * dTb + grad - 2 * rb * saa;
    T dFirst = first * (LD * i13 * den / (3 * r) - 1 / r);
    o.va = o.va + w * (dFirst - 4 * LA * den * rb / r - LA * LB * (dom * B + om * dBa));
    o.vb = o.vb + w * (dFirst - 4 * LA * den * ra / r - LA * LB * (dom * B + om * dBb));

    T both = ab * (47 - 7 * de) / 18 - r2;          // coefficient of the total sigma
    T own = r2 - ab * (45 - de) / 18, c = -w * LA * LB * om;
    o.saa = o.saa + c * (both + own - ab * (de - 11) / 9 * ra / r - rb * rb);
    o.sbb = o.sbb + c * (both + own - ab * (de - 11) / 9 * rb / r - ra * ra);
    o.sab = o.sab + c * 2 * both;
}

// ---------------------------------------------------------------- pieces given by their energy alone

// Add w times energy(rho, s, tau) of each spin
template <class T, class F> static void eachSpin(double w, const In<T> &i, Out<T> &o, F energy) {
    auto one = [&](const T &r, const T &s, const T &t, T &dr, T &ds, T &dt) {
        if (value(r) < TINY) return;
        Dual<T, 3> e = energy(variable<3>(r, 0), variable<3>(s, 1), variable<3>(t, 2));
        o.e = o.e + w * e.v; dr = dr + w * e.d[0]; ds = ds + w * e.d[1]; dt = dt + w * e.d[2];
    };
    one(i.ra, i.saa, i.ta, o.va, o.saa, o.ta);
    one(i.rb, i.sbb, i.tb, o.vb, o.sbb, o.tb);
}

// Short-range part of the exchange energy e of electrons with density r, for the repulsion
// erfc(omega r) / r: that of a uniform gas with the density at which it would have this
// energy (Iikura, Tsuneda, Yanai and Hirao, J. Chem. Phys. 115, 3540)
template <class T> static T shortRange(double omega, const T &r, const T &e) {
    T q = -4.5 * PI / (omega * omega) * r * r / e;              // (k_F / omega)^2
    if (value(q) > 1) {
        T y = sqrt(q), h = (1 - exp(-q)) / q;
        return e * (1 - 4.0 / 3 * (::sqrt(PI) * erf(y) / y - (h * (q - 0.5) + 0.5) / q));
    }
    T sum(0);
    double f = 1.0 / 1307674368000;                             // 1 / k!
    for (int k = 15; k > 0; f *= k--) sum = -q * (sum + f * (2.0 / (2 * k + 1) - 1.0 / (k + 1) - 0.5 / ((k + 1) * (k + 2))));
    return -4.0 / 3 * e * sum;
}

template <class T> static T becke88Energy(const T &r, const T &s0) {
    T r43 = r * cbrt(r), x = sqrt(atLeast(s0, 1e-20 * pow2(value(r43)))) / r43;
    return -(r43 * (CX + 0.0042 * x * x / (1 + 6 * 0.0042 * x * asinh(x))));
}

// Functionals after B97 (Becke, J. Chem. Phys. 107, 8554), here with short-range exchange
// (Chai and Head-Gordon, J. Chem. Phys. 128, 084106): the energies of the uniform gas times
// power series in u = g x / (1 + g x), for x = s / rho^(8/3). Five coefficients c each for
// exchange, and for the correlation of the same and of opposite spins.
template <class T> static T series(const double *c, double g, const T &x) {
    T u = g * x / (1 + g * x);
    return c[0] + u * (c[1] + u * (c[2] + u * (c[3] + u * c[4])));
}
template <class T> static void b97(double omega, const double *c, const In<T> &i, Out<T> &o) {
    eachSpin(1, i, o, [&](const auto &r, const auto &s, const auto &) {
        auto r13 = cbrt(r), x = s / pow2(r * r13);
        return shortRange(omega, r, -CX * r * r13) * series(c, 0.004, x) + r * pw92Same(RS / r13) * series(c + 5, 0.2, x);
    });
    if (value(i.ra) < TINY || value(i.rb) < TINY) return;
    typedef Dual<T, 4> D;
    D a = variable<4>(i.ra, 0), b = variable<4>(i.rb, 1), saa = variable<4>(i.saa, 2), sbb = variable<4>(i.sbb, 3);
    D a13 = cbrt(a), b13 = cbrt(b), r = a + b;
    D x = 0.5 * (saa / pow2(a * a13) + sbb / pow2(b * b13));
    D e = r * pw92Rounded(RS / cbrt(r), (a - b) / r) - a * pw92Same(RS / a13) - b * pw92Same(RS / b13);
    e = e * series(c + 10, 0.006, x);
    o.e = o.e + e.v; o.va = o.va + e.d[0]; o.vb = o.vb + e.d[1]; o.saa = o.saa + e.d[2]; o.sbb = o.sbb + e.d[3];
}

// The functional wB97M-V (Mardirossian and Head-Gordon, J. Chem. Phys. 144, 214110): as b97,
// but the series are in u and in w = (U - tau) / (U + tau), which compares tau with that of
// the uniform gas, U = k rho^(5/3). Three coefficients c for exchange, for 1, u and w; five for
// the correlation of the same spins, for 1, u^4, w, w^2 and w^4 u^3; and six for opposite spins,
// for 1, w, w^2, w^2 u, w^6 and w^6 u.
template <class T> static void b97m(double omega, const double *c, const In<T> &i, Out<T> &o) {
    static const double k = 0.3 * pow2(::cbrt(6 * PI * PI));
    const double A = 0.01554535;                                // of pw92, for one spin only
    auto own = [=](const auto &r) { return pwFit(RS / cbrt(r), A, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517).e; };
    eachSpin(1, i, o, [&](const auto &r, const auto &s, const auto &t) {
        auto r13 = cbrt(r), x = s / pow2(r * r13), U = k * r * r13 * r13, w = (U - t) / (U + t);
        auto u = 0.004 * x / (1 + 0.004 * x), v = 0.2 * x / (1 + 0.2 * x), w2 = w * w;
        return shortRange(omega, r, -CX * r * r13) * (c[0] + c[1] * u + c[2] * w)
            + r * own(r) * (c[3] + c[4] * pow4(v) + w * c[5] + w2 * (c[6] + c[7] * w2 * pow3(v)));
    });
    if (value(i.ra) < TINY || value(i.rb) < TINY) return;
    typedef Dual<T, 6> D;
    D a = variable<6>(i.ra, 0), b = variable<6>(i.rb, 1), saa = variable<6>(i.saa, 2), sbb = variable<6>(i.sbb, 3);
    D a13 = cbrt(a), b13 = cbrt(b), r = a + b;
    // Relative to the uniform gas
    D ta = atLeast(variable<6>(i.ta, 4) / (k * a * a13 * a13), 1e-12), tb = atLeast(variable<6>(i.tb, 5) / (k * b * b13 * b13), 1e-12);
    D x = 0.003 * (saa / pow2(a * a13) + sbb / pow2(b * b13)), u = x / (1 + x);
    D sum = ta + tb, both = 2 * ta * tb, w = (sum - both) / (sum + both), w2 = w * w;
    D e = r * pw92(RS / cbrt(r), notQuite((a - b) / r)).e - a * own(a) - b * own(b);
    e = e * (c[8] + c[9] * w + w2 * (c[10] + c[11] * u + pow2(w2) * (c[12] + c[13] * u)));
    o.e = o.e + e.v; o.va = o.va + e.d[0]; o.vb = o.vb + e.d[1]; o.saa = o.saa + e.d[2]; o.sbb = o.sbb + e.d[3];
    o.ta = o.ta + e.d[4]; o.tb = o.tb + e.d[5];
}

// r2SCAN (Furness, Kaplan, Ning, Perdew and Sun, J. Phys. Chem. Lett. 11, 8208). It goes
// between limits for one orbital (alpha = 0) and for slowly varying densities (alpha = 1).
static const double ETA = 0.001, DP4 = 0.361 * 0.361 * 0.361 * 0.361;
static const double KF = ::cbrt(3 * PI * PI);                 // k_F / rho^(1/3)
struct Switch { double c1, c2, d, a[8]; };                      // between the limits
static const Switch EXCHANGE = {0.667, 0.8, 1.24, {1, -0.667, -0.4445555, -0.663086601049, 1.451297044490, -0.887998041597, 0.234528941479, -0.023185843322}};
static const Switch CORRELATION = {0.64, 1.5, 0.7, {1, -0.64, -0.4352, -1.535685604549, 3.061560252175, -1.915710236206, 0.516884468372, -0.051848879792}};
static double slopeAt1(const Switch &f) { double s = 0; for (int k = 1; k < 8; k++) s += k * f.a[k]; return s; }

template <class T> static T between(const Switch &f, const T &alpha) {
    if (value(alpha) <= 0) return exp(-f.c1 * alpha / (1 - alpha));
    if (value(alpha) > 2.5) return -f.d * exp(f.c2 / (1 - alpha));
    T s(f.a[7]);
    for (int k = 6; k >= 0; k--) s = s * alpha + f.a[k];
    return s;
}

// Of electrons without polarization, with density r and s = |grad r|^2
template <class T> static T r2scanExchange(const T &r, const T &s, const T &tau) {
    static const double c = (20.0 / 27 + ETA * 5 / 3) * 0.174 * slopeAt1(EXCHANGE);
    const double k1 = 0.065, h0 = 1.174;
    T r13 = cbrt(r), uniform = KF * KF * r * r13 * r13;             // k_F^2 rho
    T p = atLeast(s / (4 * r * uniform), 1e-16), weizsaecker = s / (8 * r);
    T alpha = (tau - weizsaecker) / (0.3 * uniform + ETA * weizsaecker);
    T x = (c * exp(-(p * p) / DP4) + 10.0 / 81) * p, h1 = 1 + k1 - k1 / (1 + x / k1);
    T enhance = (h1 + between(EXCHANGE, alpha) * (h0 - h1)) * (1 - exp(-4.9479 / sqrt(sqrt(p))));
    static const double most = 0.75 * ::cbrt(3 / PI);
    return -most * r * r13 * enhance;
}

template <class T> static T r2scanCorrelation(const T &ra, const T &rb, const T &s, const T &tau) {
    const double b1 = 0.0285764, b2 = 0.0889, b3 = 0.125541, chi = 0.12802585262625815;
    static const double gamma = (1 - ::log(2.0)) / (PI * PI), slope = slopeAt1(CORRELATION);
    T r = ra + rb, z = notQuite((ra - rb) / r), r13 = cbrt(r), rs = RS / r13, root = sqrt(rs);
    T up = cbrt(1 + z), down = cbrt(1 - z), up2 = up * up, down2 = down * down;
    T phi = (up2 + down2) / 2, g3 = gamma * pow3(phi), ds = ((1 + z) * up2 + (1 - z) * down2) / 2;
    T uniform = KF * KF * r * r13 * r13, weizsaecker = s / (8 * r), p = s / (4 * r * uniform);
    T alpha = (tau - weizsaecker) / (0.3 * uniform * ds + ETA * weizsaecker);
    // For one orbital
    T z6 = pow2(z * z * z), polarized = (1 - 2.363 * (::cbrt(2.0) - 1) * fzeta(z)) * (1 - z6 * z6);
    T den = 1 + b2 * root + b3 * rs, l0 = -b1 / den, dl0 = b1 * (b2 / (2 * root) + b3) / (den * den);
    T e0 = (l0 + b1 * log(1 + (exp(-l0 / b1) - 1) * (1 - 1 / sqrt(sqrt(1 + 4 * chi * p))))) * polarized;
    // For slowly varying densities
    Local<T> l = pw92(rs, z);
    T w1 = exp(-l.e / g3) - 1, t2 = PI / 16 * s / (phi * phi * KF * r13 * r * r);
    T y = 0.06672455060314922 * (1 + 0.1 * rs) / (1 + 0.1778 * rs) * t2 / (gamma * w1);
    T dy = slope / 27 / (g3 * ds * w1) * (20 * rs * (dl0 * polarized - l.drs) - 45 * ETA * (l0 * polarized - l.e)) * p * exp(-(p * p) / DP4);
    T e1 = l.e + g3 * log(1 + w1 * (1 - 1 / sqrt(sqrt(1 + 4 * (y - dy)))));
    return r * (e1 + between(CORRELATION, alpha) * (e0 - e1));
}

template <class T> static void r2scan(double w, const In<T> &i, Out<T> &o) {
    eachSpin(w, i, o, [](const auto &r, const auto &s, const auto &t) { return 0.5 * r2scanExchange(2 * r, 4 * s, 2 * t); });
    Dual<T, 4> e = r2scanCorrelation(variable<4>(i.ra, 0), variable<4>(i.rb, 1), variable<4>(i.saa + 2 * i.sab + i.sbb, 2), variable<4>(i.ta + i.tb, 3));
    o.e = o.e + w * e.v; o.va = o.va + w * e.d[0]; o.vb = o.vb + w * e.d[1];
    T s = w * e.d[2], t = w * e.d[3];
    o.saa = o.saa + s; o.sab = o.sab + 2 * s; o.sbb = o.sbb + s;
    o.ta = o.ta + t; o.tb = o.tb + t;
}

// ---------------------------------------------------------------- interface

// What a functional is made of: weights of the pieces, and then omega and the coefficients
// of b97 and b97m
enum { SLATER, VWN5, VWN_RPA, BECKE88, SHORT_BECKE88, PBE_X, PBE_C, LYP, R2SCAN, OMEGA, B97, B97M = B97 + 15 };

template <class T> static Out<T> energyDensity(const double *m, const In<T> &i) {
    Out<T> o = {T(0), T(0), T(0), T(0), T(0), T(0), T(0), T(0)};
    if (m[SLATER]) slater(m[SLATER], i, o);
    if (m[VWN5]) local(m[VWN5], i, o, [](const T &rs, const T &z) { return vwn5(rs, z); });
    if (m[VWN_RPA]) local(m[VWN_RPA], i, o, [](const T &rs, const T &z) { return vwnRPA(rs, z); });
    if (m[BECKE88]) bySpin(m[BECKE88], i, o, [](const T &r, const T &s, T &e, T &dr, T &ds) { becke88(r, s, e, dr, ds); });
    if (m[SHORT_BECKE88]) eachSpin(m[SHORT_BECKE88], i, o, [&](const auto &r, const auto &s, const auto &) { return shortRange(m[OMEGA], r, becke88Energy(r, s)); });
    if (m[PBE_X]) bySpin(m[PBE_X], i, o, [](const T &r, const T &s, T &e, T &dr, T &ds) { pbeX(r, s, e, dr, ds); });
    if (m[PBE_C]) pbeC(m[PBE_C], i, o);
    if (m[LYP]) lyp(m[LYP], i, o);
    if (m[R2SCAN]) r2scan(m[R2SCAN], i, o);
    if (m[B97]) b97(m[OMEGA], m + B97, i, o);
    if (m[B97M]) b97m(m[OMEGA], m + B97M, i, o);
    return o;
}

static const double SMALLEST = 1e-11;               // density that counts

static In<double> variables(int np, int nq, int spins, const double *rho, int k) {
    const double *a = rho + k, *b = rho + (spins == 2 ? nq * np : 0) + k;
    In<double> i = {*a > 0 ? *a : 0, *b > 0 ? *b : 0, 0, 0, 0, 0, 0};
    for (int q = 1; q < 4; q++) {
        i.saa += a[q * np] * a[q * np];
        i.sab += a[q * np] * b[q * np];
        i.sbb += b[q * np] * b[q * np];
    }
    if (nq > 4) { i.ta = a[4 * np]; i.tb = b[4 * np]; }
    return i;
}

// Weighted derivatives f of the energy by the nq quantities of rho for each spin (see
// grid.hpp), at np points with weights w. sums[0] += energy, sums[1] += electrons
API(void, functional)(int np, const double *m, int nq, int spins, const double *w, const double *rho, double *f, double *sums) {
    for (int k = 0; k < np; k++) {
        In<double> i = variables(np, nq, spins, rho, k);
        for (int s = 0; s < spins; s++) for (int q = 0; q < nq; q++) f[(s * nq + q) * np + k] = 0;
        sums[1] += w[k] * (i.ra + i.rb);
        if (i.ra + i.rb < SMALLEST) continue;
        Out<double> o = energyDensity(m, i);
        sums[0] += w[k] * o.e;
        for (int s = 0; s < spins; s++) {
            double *v = f + s * nq * np + k;
            *v = w[k] * (s ? o.vb : o.va);
            const double *own = rho + s * nq * np + k, *other = rho + (spins == 2 ? 1 - s : 0) * nq * np + k;
            for (int q = 1; q < 4; q++) v[q * np] = w[k] * (2 * (s ? o.sbb : o.saa) * own[q * np] + o.sab * other[q * np]);
            if (nq > 4) v[4 * np] = w[k] * (s ? o.tb : o.ta);
        }
    }
}

// Weighted first and second derivatives of the energy density by its variables, SECOND
// numbers per point
static const int SECOND = VARIABLES * (1 + VARIABLES);
API(void, functionalSecond)(int np, const double *m, int nq, int spins, const double *w, const double *rho, double *out) {
    for (int k = 0; k < np; k++, out += SECOND) {
        In<double> i = variables(np, nq, spins, rho, k);
        for (int x = 0; x < SECOND; x++) out[x] = 0;
        if (i.ra + i.rb < SMALLEST) continue;
        double x[VARIABLES] = {i.ra, i.rb, i.saa, i.sab, i.sbb, i.ta, i.tb};
        Dual<double, VARIABLES> d[VARIABLES];
        for (int a = 0; a < VARIABLES; a++) d[a] = variable<VARIABLES>(x[a], a);
        Out<Dual<double, VARIABLES>> o = energyDensity(m, In<Dual<double, VARIABLES>>{d[0], d[1], d[2], d[3], d[4], d[5], d[6]});
        const Dual<double, VARIABLES> *v[VARIABLES] = {&o.va, &o.vb, &o.saa, &o.sab, &o.sbb, &o.ta, &o.tb};
        // A spin without density does not respond
        bool noA = i.ra < SMALLEST, noB = i.rb < SMALLEST, off[VARIABLES] = {noA, noB, noA, noA || noB, noB, noA, noB};
        for (int a = 0; a < VARIABLES; a++) {
            out[a] = w[k] * v[a]->v;
            for (int b = 0; b < VARIABLES; b++) if (!off[a] && !off[b]) out[VARIABLES * (1 + a) + b] = w[k] * v[a]->d[b];
        }
    }
}

// Changes df of the f of functional() for count changes drho of the densities, one after
// the other, from the output of functionalSecond
API(void, functionalResponse)(int count, int np, int nq, int spins, int triplet, const double *rho, const double *second, const double *drho, double *df) {
    int step = spins == 2 ? nq * np : 0;
    double t = triplet ? -1 : 1;            // the change of the other spin of a closed shell
    for (int y = 0; y < count; y++, drho += spins * nq * np, df += spins * nq * np) for (int k = 0; k < np; k++) {
        const double *a = rho + k, *b = a + step, *da = drho + k, *db = da + step, *first = second + k * SECOND;
        double x[VARIABLES] = {*da, t * *db, 0, 0, 0, 0, 0}, v[VARIABLES];
        for (int q = np; q < 4 * np; q += np) {
            x[2] += 2 * a[q] * da[q];
            x[3] += t * a[q] * db[q] + b[q] * da[q];
            x[4] += 2 * t * b[q] * db[q];
        }
        if (nq > 4) { x[5] = da[4 * np]; x[6] = t * db[4 * np]; }
        for (int i = 0; i < VARIABLES; i++) {
            v[i] = 0;
            for (int j = 0; j < VARIABLES; j++) v[i] += first[VARIABLES * (1 + i) + j] * x[j];
        }
        for (int s = 0; s < spins; s++) {
            double *f = df + s * nq * np + k;
            *f = v[s];
            const double *own = s ? b : a, *other = s ? a : b, *dOwn = s ? db : da, *dOther = s ? da : db;
            int ss = s ? 4 : 2;
            for (int q = np; q < 4 * np; q += np)
                f[q] = 2 * (v[ss] * own[q] + first[ss] * dOwn[q]) + v[3] * other[q] + t * first[3] * dOther[q];
            if (nq > 4) f[4 * np] = v[5 + s];
        }
    }
}
