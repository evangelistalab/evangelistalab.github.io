// Integrals over pairs of groups of basis functions. Blocks are (functions of A) x
// (functions of B).

// ---------------------------------------------------------------- overlap and kinetic energy

// use(c, u, v) for the terms of the product number ab of two solid harmonics: the
// coefficient, and the powers of x, y and z on A and on B
template <class F> static inline void eachTerm(const Pair &q, int ab, F use) {
    const Solid &A = solid[q.A->l][ab / q.nb], &B = solid[q.B->l][ab % q.nb];
    for (int x = 0; x < A.n; x++) for (int y = 0; y < B.n; y++) use(A.c[x] * B.c[y], A.p[x], B.p[y]);
}

// Along one axis, for powers u and v: overlaps o and kinetic integrals t with 0 to
// order derivatives by A
static inline void alongAxis(const E1 &E, const Product &q, int u, int v, int order, double *o, double *t) {
    double a = q.a, b = q.b;
    auto overlap = [&](int i) { return E[i][v][0]; };
    // -1/2 d2/dx2 (x^v e^(-bx2)) = b(2v+1) x^v - 2b^2 x^(v+2) - v(v-1)/2 x^(v-2)
    auto kinetic = [&](int i) {
        return b * (2 * v + 1) * E[i][v][0] - 2 * b * b * E[i][v + 2][0] - (v > 1 ? 0.5 * v * (v - 1) * E[i][v - 2][0] : 0);
    };
    auto derive = [&](auto f, double *out) {
        out[0] = f(u);
        if (order > 0) out[1] = 2 * a * f(u + 1) - (u ? u * f(u - 1) : 0);
        if (order > 1) out[2] = 4 * a * a * f(u + 2) - 2 * a * (2 * u + 1) * f(u) + (u > 1 ? u * (u - 1) * f(u - 2) : 0);
    };
    derive(overlap, o);
    derive(kinetic, t);
}

// Products over the axes, with d derivatives along each
struct Axes {
    double o[3][3], t[3][3];
    Axes(const E1 *E, const Product &q, const unsigned char *u, const unsigned char *v, int order) {
        for (int k = 0; k < 3; k++) alongAxis(E[k], q, u[k], v[k], order, o[k], t[k]);
    }
    double overlap(const int *d) const { return o[0][d[0]] * o[1][d[1]] * o[2][d[2]]; }
    double kinetic(const int *d) const {
        return t[0][d[0]] * o[1][d[1]] * o[2][d[2]] + o[0][d[0]] * t[1][d[1]] * o[2][d[2]] + o[0][d[0]] * o[1][d[1]] * t[2][d[2]];
    }
};

// Potential of the nuclei and of the local part of the core potentials at the
// Hermite functions up to degree L, and optionally one row per source atom
static void potential(int L, const Product &t, double *__restrict pot, double *byAtom) {
    int nh = NH(L);
    double p = t.p;
    V R[NH(LMAX)];
    memset(pot, 0, sizeof(double) * nh);
    if (byAtom) memset(byAtom, 0, sizeof(double) * nh * natom);
    auto put = [&](int c, int h, double r) { pot[h] += r; if (byAtom) byAtom[c * nh + h] += r; };
    for (int c = 0; c < natom; c++) {
        const double *C = xyz + 4 * c;
        double x[3] = {t.P[0] - C[0], t.P[1] - C[1], t.P[2] - C[2]}, alpha[2] = {p, p}, scale[2] = {-C[3] * 2 * PI / p, 0};
        V X[3] = {D2::splat(x[0]), D2::splat(x[1]), D2::splat(x[2])};
        hermiteR(L, alpha, x[0] * x[0] + x[1] * x[1] + x[2] * x[2], X, scale, R);
        for (int h = 0; h < nh; h++) put(c, h, low(R[h]));
    }
    for (int e = 0; e < necp; e++) {
        int c = (int)ecp[3 * e];
        double z = ecp[3 * e + 1], mu = p * z / (p + z), g[3][LPAIR + 3], s = ecp[3 * e + 2] * pow(PI / (p + z), 1.5);
        for (int k = 0; k < 3; k++) {
            double x = t.P[k] - xyz[4 * c + k];
            g[k][0] = exp(-mu * x * x);
            for (int n = 0; n < L; n++) g[k][n + 1] = -2 * mu * (x * g[k][n] + (n ? n * g[k][n - 1] : 0));
        }
        for (int h = 0; h < nh; h++) put(c, h, s * g[0][TUV[h][0]] * g[1][TUV[h][1]] * g[2][TUV[h][2]]);
    }
}

// Overlap, kinetic energy, potential and dipole x, y, z: six blocks
API(void, oneElectron)(int ia, int ib, double *out) {
    Pair q(ia, ib);
    int nh = NH(q.L);
    memset(out, 0, sizeof(double) * 6 * q.size);
    eachPrimitive(q, 0, 2, [&](int i, int j, const Product &t, const E1 *E) {
        static const int none[3] = {0, 0, 0};
        double prim[6][NAB], pot[NH(LPAIR)];
        expandAll(q, t.a, E, 0);
        potential(q.L, t, pot, 0);
        for (int ab = 0; ab < q.nab; ab++) {
            const double *h = H0 + ab * nh;
            double kinetic = 0;
            eachTerm(q, ab, [&](double c, const unsigned char *u, const unsigned char *v) { kinetic += c * Axes(E, t, u, v, 0).kinetic(none); });
            prim[0][ab] = t.s * h[0];
            prim[1][ab] = t.s * kinetic;
            prim[2][ab] = dot(h, pot, nh);
            for (int k = 0; k < 3; k++) prim[3 + k][ab] = t.s * (t.P[k] * h[0] + (q.L ? h[1 + k] : 0));
        }
        for (int k = 0; k < 6; k++) q.contract(i, j, prim[k], out + k * q.size, 1);
    });
}

// Repulsion from Gaussian charges, one block. list: atom, exponent and charge of
// each, for an even number of them, with every two on the same atom
API(void, screening)(int ia, int ib, int count, const double *list, double *out) {
    Pair q(ia, ib);
    int nh = NH(q.L);
    memset(out, 0, sizeof(double) * q.size);
    eachPrimitive(q, 0, 0, [&](int i, int j, const Product &t, const E1 *E) {
        double prim[NAB], pot[NH(LPAIR)] = {0};
        V R[NH(LMAX)], X[3];
        expandAll(q, t.a, E, 0);
        for (const double *g = list; g < list + 3 * count; g += 6) {
            double r2 = 0, alpha[2], scale[2];
            for (int k = 0; k < 3; k++) { double x = t.P[k] - xyz[4 * (int)g[0] + k]; X[k] = D2::splat(x); r2 += x * x; }
            for (int k = 0; k < 2; k++) {
                double z = g[3 * k + 1];
                alpha[k] = t.p * z / (t.p + z);
                scale[k] = g[3 * k + 2] * 2 * PI / t.p * sqrt(z / (t.p + z));
            }
            hermiteR(q.L, alpha, r2, X, scale, R);
            for (int h = 0; h < nh; h++) pot[h] += low(R[h]) + high(R[h]);
        }
        for (int ab = 0; ab < q.nab; ab++) prim[ab] = dot(H0 + ab * nh, pot, nh);
        q.contract(i, j, prim, out, 1);
    });
}

// ---------------------------------------------------------------- density fitting

// Coulomb integrals between the Hermite functions up to degree L at P, with
// exponent p, and all fitting functions: H (functions x naux). With omega, for the
// repulsion erf(omega r) / r at long range only.
static void hermiteFit(int L, double p, const double *P, double *__restrict H, double omega = 0) {
    int nh = NH(L), atom = -1;
    V R[NH(LMAX)], X[3];
    double r2 = 0;
    memset(H, 0, sizeof(double) * nh * naux);
    for (int f = 0; f < nfit; f++) {
        const Fit &t = fits[f];
        const FitData &g = fitData[f];
        if (t.atom != atom) {
            atom = t.atom;
            r2 = 0;
            for (int k = 0; k < 3; k++) { double x = P[k] - xyz[4 * atom + k]; X[k] = D2::splat(x); r2 += x * x; }
        }
        double alpha[2], scale[2];
        for (int k = 0; k < 2; k++) {
            double q = g.q[k];
            alpha[k] = p * q / (p + q);
            scale[k] = g.c[k] * 34.986836655249725 / (p * q * sqrt(p + q));     // 2 pi^(5/2)
            if (omega) {
                double part = omega * omega / (alpha[k] + omega * omega);
                alpha[k] *= part;
                scale[k] *= sqrt(part);
            }
            for (int i = 0; i < t.l; i++) scale[k] *= -0.5 / q;
        }
        hermiteR(L + t.l, alpha, r2, X, scale, R);
        for (int m = 0; m < 2 * t.l + 1; m++) {
            const Solid &S = solid[t.l][m];
            double *o0 = H + t.s0 + m, *o1 = H + t.s1 + m;
            for (int h = 0; h < nh; h++, o0 += naux, o1 += naux) {
                const short *ix = SUM[h];
                V v = mul(D2::splat(S.c[0]), R[ix[S.h[0]]]);
                for (int x = 1; x < S.n; x++) v = D2::madd(D2::splat(S.c[x]), R[ix[S.h[x]]], v);
                *o0 += low(v);
                *o1 += high(v);
            }
        }
    }
}

// use(atom, P, c, h, H) for every term of the fitting functions P: c times the Hermite
// function h, and the integrals H of these, of degrees up to more than its own, with
// all fitting functions
template <class F> static void eachFit(double omega, int more, F use) {
    Scope scope;
    double *H = temp<double>((double)NH(LAUX + more) * naux);
    for (int f = 0; f < nfit; f++) for (int k = 0; k < 2; k++) {
        const Fit &t = fits[f];
        double q = fitData[f].q[k], c = fitData[f].c[k] * pow(2 * q, -t.l);
        if (c == 0) continue;
        hermiteFit(t.l + more, q, xyz + 4 * t.atom, H, omega);
        for (int m = 0; m < 2 * t.l + 1; m++) {
            const Solid &S = solid[t.l][m];
            for (int x = 0; x < S.n; x++) use(t.atom, (k ? t.s1 : t.s0) + m, c * S.c[x], S.h[x], H);
        }
    }
}

// Coulomb metric (P|Q). Here and for its derivatives, omega > 0 stands for the repulsion
// erf(omega r) / r instead of 1 / r.
API(void, metric)(double omega, double *M) {
    memset(M, 0, sizeof(double) * naux * naux);
    eachFit(omega, 0, [&](int, int P, double c, int h, const double *H) { axpy(c, H + h * naux, M + P * naux, naux); });
}

// T += expansions H of some products (rows x functions up to degree L) times the integrals
// F of the functions
static void expandedProducts(int rows, int L, double p, const double *H, const double *F, double *T) {
    // Skip the zeros and their rounding errors. The coefficients of degree n go
    // as (1/2p)^n, so for compact functions even tiny ones count.
    double small[LPAIR + 2] = {1e-15}, c[NH(LPAIR + 1)];
    int ix[NH(LPAIR + 1)], nh = NH(L);
    for (int n = 1; n <= L; n++) small[n] = small[n - 1] * (p > 0.5 ? 0.5 / p : 1);
    for (int r = 0; r < rows; r++) {
        const double *e = H + r * nh;
        int n = 0;
        for (int h = 0; h < nh; h++) if (fabs(e[h]) > small[TUV[h][0] + TUV[h][1] + TUV[h][2]]) { c[n] = e[h]; ix[n++] = h; }
        combine(n, c, ix, F, naux, T + r * naux, naux);
    }
}

// Three-center integrals (mu nu|P): a row of all fitting functions for each product
API(void, threeCenter)(int ia, int ib, double *out) {
    Pair q(ia, ib);
    int nh = NH(q.L);
    Scope scope;
    double *F = temp<double>((double)nh * naux), *T = temp<double>((double)q.nab * naux);
    memset(out, 0, sizeof(double) * q.size * naux);
    eachPrimitive(q, 0, 0, [&](int i, int j, const Product &t, const E1 *E) {
        expandAll(q, t.a, E, 0);
        hermiteFit(q.L, t.p, t.P, F);
        memset(T, 0, sizeof(double) * q.nab * naux);
        expandedProducts(q.nab, q.L, t.p, H0, F, T);
        q.contract(i, j, T, out, naux);
    });
}
