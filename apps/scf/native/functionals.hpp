// Exchange-correlation functionals, spin-polarized, with first derivatives by hand
// and second derivatives from the same code run on dual numbers.
//
// Every piece adds its energy density and derivatives, times a weight, to o:
// de/d(rho_a), de/d(rho_b), de/d(s_aa), de/d(s_ab), de/d(s_bb), where
// s_st = grad rho_s . grad rho_t.

static const double TINY = 1e-14;

// A number with its derivatives by the five variables
struct Dual {
    double v, d[5];
    Dual() {}
    Dual(double x) : v(x), d{0, 0, 0, 0, 0} {}
};
static inline Dual chain(const Dual &a, double v, double dv) { Dual r; r.v = v; for (int i = 0; i < 5; i++) r.d[i] = dv * a.d[i]; return r; }
static inline Dual operator+(const Dual &a, const Dual &b) { Dual r; r.v = a.v + b.v; for (int i = 0; i < 5; i++) r.d[i] = a.d[i] + b.d[i]; return r; }
static inline Dual operator-(const Dual &a, const Dual &b) { Dual r; r.v = a.v - b.v; for (int i = 0; i < 5; i++) r.d[i] = a.d[i] - b.d[i]; return r; }
static inline Dual operator-(const Dual &a) { return chain(a, -a.v, -1); }
static inline Dual operator*(const Dual &a, const Dual &b) { Dual r; r.v = a.v * b.v; for (int i = 0; i < 5; i++) r.d[i] = a.d[i] * b.v + a.v * b.d[i]; return r; }
static inline Dual operator/(const Dual &a, const Dual &b) { Dual r; double q = 1 / b.v; r.v = a.v * q; for (int i = 0; i < 5; i++) r.d[i] = (a.d[i] - r.v * b.d[i]) * q; return r; }
#define MIXED(op) static inline Dual operator op(const Dual &a, double b) { return a op Dual(b); } static inline Dual operator op(double a, const Dual &b) { return Dual(a) op b; }
MIXED(+) MIXED(-) MIXED(/)
static inline Dual operator*(const Dual &a, double b) { return chain(a, a.v * b, b); }
static inline Dual operator*(double a, const Dual &b) { return chain(b, a * b.v, a); }
static inline Dual sqrt(const Dual &a) { double s = ::sqrt(a.v); return chain(a, s, s > 0 ? 0.5 / s : 0); }
static inline Dual cbrt(const Dual &a) { double s = ::cbrt(a.v); return chain(a, s, s != 0 ? 1 / (3 * s * s) : 0); }
static inline Dual exp(const Dual &a) { double s = ::exp(a.v); return chain(a, s, s); }
static inline Dual log(const Dual &a) { return chain(a, ::log(a.v), 1 / a.v); }
static inline Dual atan(const Dual &a) { return chain(a, ::atan(a.v), 1 / (1 + a.v * a.v)); }
static inline Dual asinh(const Dual &a) { return chain(a, ::asinh(a.v), 1 / ::sqrt(1 + a.v * a.v)); }
static inline double value(double a) { return a; }
static inline double value(const Dual &a) { return a.v; }

template <class T> static inline T pow2(const T &x) { return x * x; }
template <class T> static inline T pow3(const T &x) { return x * x * x; }
template <class T> static inline T pow4(const T &x) { return pow2(x * x); }
template <class T> static inline T atLeast(const T &x, double m) { return value(x) > m ? x : T(m); }

template <class T> struct In { T ra, rb, saa, sab, sbb; };
template <class T> struct Out { T e, va, vb, saa, sab, sbb; };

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

template <class T> static void pbeC(double w, const In<T> &i, Out<T> &o) {
    const double beta = 0.06672455060314922;
    static const double gamma = (1 - ::log(2.0)) / (PI * PI), b = beta / gamma;
    T r = i.ra + i.rb, z = (i.ra - i.rb) / r, rs = RS / cbrt(r);
    if (value(z) > 1 - 1e-12) z = T(1 - 1e-12);
    if (value(z) < -1 + 1e-12) z = T(-1 + 1e-12);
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

// ---------------------------------------------------------------- interface

// Weights m of slater, vwn5, vwnRPA, becke88, pbeX, pbeC and lyp
template <class T> static Out<T> energyDensity(const double *m, const In<T> &i) {
    Out<T> o = {T(0), T(0), T(0), T(0), T(0), T(0)};
    if (m[0]) slater(m[0], i, o);
    if (m[1]) local(m[1], i, o, [](const T &rs, const T &z) { return vwn5(rs, z); });
    if (m[2]) local(m[2], i, o, [](const T &rs, const T &z) { return vwnRPA(rs, z); });
    if (m[3]) bySpin(m[3], i, o, [](const T &r, const T &s, T &e, T &dr, T &ds) { becke88(r, s, e, dr, ds); });
    if (m[4]) bySpin(m[4], i, o, [](const T &r, const T &s, T &e, T &dr, T &ds) { pbeX(r, s, e, dr, ds); });
    if (m[5]) pbeC(m[5], i, o);
    if (m[6]) lyp(m[6], i, o);
    return o;
}

static const double SMALLEST = 1e-11;               // density that counts

static In<double> variables(int np, int gga, int spins, const double *rho, int k) {
    const double *a = rho + k, *b = rho + (spins == 2 ? (gga ? 4 : 1) * np : 0) + k;
    In<double> i = {*a > 0 ? *a : 0, *b > 0 ? *b : 0, 0, 0, 0};
    if (gga) for (int q = 1; q < 4; q++) {
        i.saa += a[q * np] * a[q * np];
        i.sab += a[q * np] * b[q * np];
        i.sbb += b[q * np] * b[q * np];
    }
    return i;
}

// Weighted derivatives f of the energy by the density of each spin and, with gga,
// by its gradient, at np points with weights w. rho and f: spins x (1 or 4) x np.
// sums[0] += energy, sums[1] += electrons
API(void, functional)(int np, const double *m, int gga, int spins, const double *w, const double *rho, double *f, double *sums) {
    int nq = gga ? 4 : 1;
    for (int k = 0; k < np; k++) {
        In<double> i = variables(np, gga, spins, rho, k);
        for (int s = 0; s < spins; s++) for (int q = 0; q < nq; q++) f[(s * nq + q) * np + k] = 0;
        sums[1] += w[k] * (i.ra + i.rb);
        if (i.ra + i.rb < SMALLEST) continue;
        Out<double> o = energyDensity(m, i);
        sums[0] += w[k] * o.e;
        for (int s = 0; s < spins; s++) {
            double *v = f + s * nq * np + k;
            *v = w[k] * (s ? o.vb : o.va);
            if (!gga) continue;
            const double *own = rho + s * nq * np + k, *other = rho + (spins == 2 ? 1 - s : 0) * nq * np + k;
            for (int q = 1; q < 4; q++) v[q * np] = w[k] * (2 * (s ? o.sbb : o.saa) * own[q * np] + o.sab * other[q * np]);
        }
    }
}

// Weighted first and second derivatives of the energy density by the five
// variables: 5 + 25 numbers per point
API(void, functionalSecond)(int np, const double *m, int gga, int spins, const double *w, const double *rho, double *out) {
    for (int k = 0; k < np; k++, out += 30) {
        In<double> i = variables(np, gga, spins, rho, k);
        for (int x = 0; x < 30; x++) out[x] = 0;
        if (i.ra + i.rb < SMALLEST) continue;
        double x[5] = {i.ra, i.rb, i.saa, i.sab, i.sbb};
        Dual d[5];
        for (int a = 0; a < 5; a++) { d[a] = Dual(x[a]); d[a].d[a] = 1; }
        Out<Dual> o = energyDensity(m, In<Dual>{d[0], d[1], d[2], d[3], d[4]});
        const Dual *v[5] = {&o.va, &o.vb, &o.saa, &o.sab, &o.sbb};
        // A spin without density does not respond
        bool off[5] = {i.ra < SMALLEST, i.rb < SMALLEST, i.ra < SMALLEST, i.ra < SMALLEST || i.rb < SMALLEST, i.rb < SMALLEST};
        for (int a = 0; a < 5; a++) {
            out[a] = w[k] * v[a]->v;
            for (int b = 0; b < 5; b++) if (!off[a] && !off[b]) out[5 + 5 * a + b] = w[k] * v[a]->d[b];
        }
    }
}

// Change df of the f of functional() for a change drho of the density and its
// gradient, from the output of functionalSecond
static void functionalResponse(int np, int gga, int spins, int triplet, const double *rho, const double *second, const double *drho, double *df) {
    int nq = gga ? 4 : 1, step = spins == 2 ? nq * np : 0;
    double t = triplet ? -1 : 1;            // the change of the other spin of a closed shell
    for (int k = 0; k < np; k++, second += 30) {
        const double *a = rho + k, *b = a + step, *da = drho + k, *db = da + step;
        double x[5] = {*da, t * *db, 0, 0, 0}, v[5];
        if (gga) for (int q = np; q < 4 * np; q += np) {
            x[2] += 2 * a[q] * da[q];
            x[3] += t * a[q] * db[q] + b[q] * da[q];
            x[4] += 2 * t * b[q] * db[q];
        }
        for (int i = 0; i < 5; i++) {
            v[i] = 0;
            for (int j = 0; j < 5; j++) v[i] += second[5 + 5 * i + j] * x[j];
        }
        for (int s = 0; s < spins; s++) {
            double *f = df + s * nq * np + k;
            *f = v[s];
            const double *own = s ? b : a, *other = s ? a : b, *dOwn = s ? db : da, *dOther = s ? da : db;
            int ss = s ? 4 : 2;
            if (gga) for (int q = np; q < 4 * np; q += np)
                f[q] = 2 * (v[ss] * own[q] + second[ss] * dOwn[q]) + v[3] * other[q] + t * second[3] * dOther[q];
        }
    }
}
