// Integrals for properties: moments, potentials and fields of the density, and the
// response to a magnetic field.
//
// In a magnetic field B, the basis functions get phases that make the results
// independent of the origin (London orbitals, or GIAOs): the product of two functions
// becomes exp[(i/2) B . (R x r)] phi_a phi_b with R = A - B, the distance of their atoms.
// Its derivative by B multiplies the product by (i/2) R x r. Derivatives by B at B = 0 are
// i times real antisymmetric matrices, and it is these that the functions below give.

// E for one more factor: the coordinate, by one more power on A, for powers up to la and
// lb, where E has up to extra terms beyond i + j
static void timesCoordinate(int la, int lb, double A, const E1 E, int extra, E1 out) {
    for (int i = 0; i <= la; i++) for (int j = 0; j <= lb; j++) for (int t = 0; t <= i + j + extra + 1; t++)
        out[i][j][t] = E[i + 1][j][t] + (t <= i + j + extra ? A * E[i][j][t] : 0);
}

// and the derivative of the Gaussian on B, or its coordinate from B
static void derivativeB(int la, int lb, double b, const E1 E, E1 out) {
    for (int i = 0; i <= la; i++) for (int j = 0; j <= lb; j++) for (int t = 0; t <= i + j + 1; t++)
        out[i][j][t] = -2 * b * E[i][j + 1][t] + (j && t < i + j ? j * E[i][j - 1][t] : 0);
}
static void fromB(int la, int lb, const E1 E, E1 out) {
    for (int i = 0; i <= la; i++) for (int j = 0; j <= lb; j++) for (int t = 0; t <= i + j + 1; t++) out[i][j][t] = E[i][j + 1][t];
}

// Expansions of phi_a phi_b times each coordinate x, y, z: 3 x nab x functions up to L + 1
static void expandMoments(const Pair &q, const E1 *E, double *out) {
    static E1 X;
    for (int k = 0; k < 3; k++) {
        int d[3] = {k == 0, k == 1, k == 2};
        timesCoordinate(q.A->l, q.B->l, q.RA[k], E[k], 0, X);
        expand(q, k == 0 ? X : E[0], k == 1 ? X : E[1], k == 2 ? X : E[2], d, out + k * q.nab * NH(q.L + 1));
    }
}

// R x v / 2 for three rows v of n numbers, in place
static void crossHalf(const double *R, int n, double *v) {
    for (int i = 0; i < n; i++) {
        double x = v[i], y = v[n + i], z = v[2 * n + i];
        v[i] = 0.5 * (R[1] * z - R[2] * y);
        v[n + i] = 0.5 * (R[2] * x - R[0] * z);
        v[2 * n + i] = 0.5 * (R[0] * y - R[1] * x);
    }
}

// (mu|d_l|nu) for the derivatives d_l by x, y and z, and (mu|r_k d_l + d_l r_k|nu) / 2 for each
// k and l, in this order: twelve antisymmetric blocks
API(void, momentum)(int ia, int ib, double *out) {
    Pair q(ia, ib);
    const double *B = xyz + 4 * q.B->atom;
    memset(out, 0, sizeof(double) * 12 * q.size);
    eachPrimitive(q, 0, 2, [&](int i, int j, const Product &t, const E1 *E) {
        double prim[12][NAB];
        memset(prim, 0, sizeof prim);
        for (int ab = 0; ab < q.nab; ab++) eachTerm(q, ab, [&](double c, const unsigned char *u, const unsigned char *v) {
            double s[3], r[3], d[3], rd[3];                             // along each axis: 1, r, d, (r d + d r) / 2
            for (int k = 0; k < 3; k++) {
                const auto &e = E[k][u[k]];
                int n = v[k];
                s[k] = e[n][0];
                r[k] = e[n + 1][0] + B[k] * s[k];
                d[k] = (n ? n * e[n - 1][0] : 0) - 2 * t.b * e[n + 1][0];
                rd[k] = (n + 0.5) * s[k] - 2 * t.b * e[n + 2][0] + B[k] * d[k];
            }
            for (int k = 0; k < 3; k++) {
                int l = (k + 1) % 3, m = (k + 2) % 3;
                prim[k][ab] += t.s * c * d[k] * s[l] * s[m];
                prim[3 + 4 * k][ab] += t.s * c * rd[k] * s[l] * s[m];
                prim[3 + 3 * k + l][ab] += t.s * c * r[k] * d[l] * s[m];
                prim[3 + 3 * k + m][ab] += t.s * c * r[k] * s[l] * d[m];
            }
        });
        for (int k = 0; k < 12; k++) q.contract(i, j, prim[k], out + k * q.size, 1);
    });
}

// Derivatives of the overlap and of the one-electron Hamiltonian, without the core
// potentials that depend on the angular momentum, by B along x, y, z: six blocks
API(void, magneticOneElectron)(int ia, int ib, double *out) {
    Pair q(ia, ib);
    int nh1 = NH(q.L + 1);
    Scope scope;
    double *H = temp<double>(3.0 * q.nab * nh1), *pot = temp<double>(nh1);
    memset(out, 0, sizeof(double) * 6 * q.size);
    eachPrimitive(q, 1, 2, [&](int i, int j, const Product &t, const E1 *E) {
        double prim[6][NAB];                                            // r, and r (T + V)
        memset(prim, 0, sizeof prim);
        double b = t.b, turn[3][NAB];                                   // (r - B) x grad on the right
        memset(turn, 0, sizeof turn);
        if (q.apart) {
            expandMoments(q, E, H);
            potential(q.L + 1, t, pot, 0);
        }
        for (int ab = 0; ab < q.nab; ab++) {
            if (q.apart) for (int k = 0; k < 3; k++) {
                const double *h = H + (k * q.nab + ab) * nh1;
                prim[k][ab] = t.s * h[0];
                prim[3 + k][ab] = dot(h, pot, nh1);
            }
            eachTerm(q, ab, [&](double c, const unsigned char *u, const unsigned char *v) {
                double s[3], r[3], T[3], rT[3], x[3], d[3];             // along each axis: 1, r, T, r T, r - B, d/dr
                for (int k = 0; k < 3; k++) {
                    int m = u[k], n = v[k];
                    auto kinetic = [&](int m) {
                        return -0.5 * ((n > 1 ? n * (n - 1) * E[k][m][n - 2][0] : 0) - 2 * b * (2 * n + 1) * E[k][m][n][0] + 4 * b * b * E[k][m][n + 2][0]);
                    };
                    s[k] = E[k][m][n][0];
                    r[k] = E[k][m + 1][n][0] + q.RA[k] * s[k];
                    T[k] = kinetic(m);
                    rT[k] = kinetic(m + 1) + q.RA[k] * T[k];
                    x[k] = E[k][m][n + 1][0];
                    d[k] = (n ? n * E[k][m][n - 1][0] : 0) - 2 * b * x[k];
                }
                for (int k = 0; k < 3; k++) {
                    int l = (k + 1) % 3, m = (k + 2) % 3;
                    turn[k][ab] += t.s * c * s[k] * (x[l] * d[m] - d[l] * x[m]);
                    if (q.apart) prim[3 + k][ab] += t.s * c * (rT[k] * s[l] * s[m] + r[k] * (T[l] * s[m] + s[l] * T[m]));
                }
            });
        }
        crossHalf(q.AB, NAB, prim[0]);
        crossHalf(q.AB, NAB, prim[3]);
        for (int k = 0; k < 3; k++) for (int ab = 0; ab < q.nab; ab++) prim[3 + k][ab] -= 0.5 * turn[k][ab];
        for (int k = 0; k < 6; k++) q.contract(i, j, prim[k], out + k * q.size, 1);
    });
}

// Derivatives of the three-center integrals by B along x, y, z: three blocks as from
// threeCenter. All are zero for two functions on the same atom.
API(void, magneticThreeCenter)(int ia, int ib, double *out) {
    Pair q(ia, ib);
    int nh1 = NH(q.L + 1), rows = 3 * q.nab;
    Scope scope;
    double *F = temp<double>((double)nh1 * naux), *T = temp<double>((double)rows * naux), *H = temp<double>((double)rows * nh1);
    memset(out, 0, sizeof(double) * 3 * q.size * naux);
    if (!q.apart) return;
    eachPrimitive(q, 1, 0, [&](int i, int j, const Product &t, const E1 *E) {
        expandMoments(q, E, H);
        crossHalf(q.AB, q.nab * nh1, H);
        hermiteFit(q.L + 1, t.p, t.P, F);
        memset(T, 0, sizeof(double) * rows * naux);
        expandedProducts(rows, q.L + 1, t.p, H, F, T);
        for (int k = 0; k < 3; k++) q.contract(i, j, T + k * q.nab * naux, out + k * q.size * naux, naux);
    });
}

// Hermite functions at some points C: use(p, R), with R_tuv = d^tuv/dP of
// (2 pi / p) F_0 up to degree L, the integrals of the functions with 1 / |r - C|
template <class F> static void atPoints(int L, const Product &t, int points, const double *at, F use) {
    V R[NH(LMAX)];
    for (int c = 0; c < points; c++) {
        const double *C = at + 3 * c;
        double x[3] = {t.P[0] - C[0], t.P[1] - C[1], t.P[2] - C[2]}, alpha[2] = {t.p, t.p}, scale[2] = {2 * PI / t.p, 0};
        V X[3] = {D2::splat(x[0]), D2::splat(x[1]), D2::splat(x[2])};
        hermiteR(L, alpha, x[0] * x[0] + x[1] * x[1] + x[2] * x[2], X, scale, R);
        use(c, R);
    }
}

// Magnetic shielding at some points, without the factor alpha^2, for the density D and
// its derivatives by the field along x, y, z, D1 (three antisymmetric matrices without
// i): adds for each point the diamagnetic part (3 x 3, by the field and by the nuclear
// moment) and the paramagnetic one (3 x 3). With e = (r - C) / |r - C|^3, the operators
// are (e x grad) for a moment at C and [(r - B) . e - e (r - B)] / 2 for both.
API(void, shielding)(int ia, int ib, const double *D, const double *D1, int points, const double *at, double *out) {
    Pair q(ia, ib);
    int nab = q.nab, nh1 = NH(q.L + 1), nh2 = NH(q.L + 2), la = q.A->l, lb = q.B->l;
    Scope scope;
    double *H = temp<double>((double)nab * nh2);
    // Expansions summed with the densities: (r - B)_m; d_m by the three D1; r_k d_m
    double *Sx = temp<double>(3 * nh1), *Sd = temp<double>(9 * nh1), *Sr = temp<double>(9 * nh2);
    static E1 X, G[3], GX;
    eachPrimitive(q, 1, 1, [&](int i, int j, const Product &t, const E1 *E) {
        double d[NAB], d1[3][NAB];
        q.gather(i, j, D, d, 1);
        for (int k = 0; k < 3; k++) q.gather(i, j, D1 + k * q.size, d1[k], 1);
        memset(Sx, 0, sizeof(double) * 3 * nh1);
        memset(Sd, 0, sizeof(double) * 9 * nh1);
        memset(Sr, 0, sizeof(double) * 9 * nh2);
        auto sum = [&](const double *weights, int nh, double *S) { for (int ab = 0; ab < nab; ab++) axpy(weights[ab], H + ab * nh, S, nh); };
        for (int m = 0; m < 3; m++) {
            int up[3] = {m == 0, m == 1, m == 2};
            fromB(la, lb, E[m], X);
            expand(q, m == 0 ? X : E[0], m == 1 ? X : E[1], m == 2 ? X : E[2], up, H);
            sum(d, nh1, Sx + m * nh1);
            derivativeB(la + 1, lb, t.b, E[m], G[m]);
            expand(q, m == 0 ? G[0] : E[0], m == 1 ? G[1] : E[1], m == 2 ? G[2] : E[2], up, H);
            for (int k = 0; k < 3; k++) sum(d1[k], nh1, Sd + (3 * k + m) * nh1);
        }
        if (q.apart) for (int k = 0; k < 3; k++) for (int m = 0; m < 3; m++) {
            int up[3] = {(m == 0) + (k == 0), (m == 1) + (k == 1), (m == 2) + (k == 2)};
            const E1 *by[3];
            for (int x = 0; x < 3; x++) by[x] = x == m ? G + x : E + x;
            timesCoordinate(la, lb, q.RA[k], *by[k], k == m, GX);
            by[k] = &GX;
            expand(q, *by[0], *by[1], *by[2], up, H);
            sum(d, nh2, Sr + (3 * k + m) * nh2);
        }
        atPoints(q.L + 3, t, points, at, [&](int c, const V *R) {
            // Integral of an expansion with e_m
            auto with = [&](const double *S, int nh, int m) {
                double s = 0;
                for (int h = 0; h < nh; h++) s -= S[h] * low(R[UP[h][m]]);
                return s;
            };
            double *dia = out + 18 * c, *para = dia + 9, xe[3][3], turned[9];
            for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) xe[k][l] = with(Sx + l * nh1, nh1, k);
            double trace = xe[0][0] + xe[1][1] + xe[2][2];
            // S by some k (3 rows, for each derivative), with (e x grad)_l
            auto turn = [&](const double *S, int nh, int k, int l) {
                int m = (l + 1) % 3, n = (l + 2) % 3;
                return with(S + (3 * k + n) * nh, nh, m) - with(S + (3 * k + m) * nh, nh, n);
            };
            for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
                dia[3 * k + l] += 0.5 * ((k == l ? trace : 0) - xe[k][l]);
                para[3 * k + l] -= turn(Sd, nh1, k, l);
                turned[3 * k + l] = q.apart ? turn(Sr, nh2, k, l) : 0;
            }
            crossHalf(q.AB, 3, turned);
            for (int x = 0; x < 9; x++) dia[x] += turned[x];
        });
    });
}

// Matrices of what a magnetic moment at some points C does to the electrons, without factors: for
// each, (e x grad) along x, y, z, with e = (r - C) / |r - C|^3, three antisymmetric blocks, and the
// second derivatives xx, xy, xz, yy, yz, zz of 1 / |r - C|, whose trace is -4 pi times the
// product of the functions there
API(void, nuclearMoments)(int ia, int ib, int points, const double *at, double *out) {
    Pair q(ia, ib);
    int nab = q.nab, nh = NH(q.L), nh1 = NH(q.L + 1), la = q.A->l, lb = q.B->l;
    Scope scope;
    double *H = temp<double>((double)nab * nh), *G = temp<double>(3.0 * nab * nh1), *prim = temp<double>(9.0 * nab);
    static E1 D[3];
    memset(out, 0, sizeof(double) * 9 * points * q.size);
    eachPrimitive(q, 0, 1, [&](int i, int j, const Product &t, const E1 *E) {
        int none[3] = {0, 0, 0};
        expand(q, E[0], E[1], E[2], none, H);
        for (int m = 0; m < 3; m++) {
            int up[3] = {m == 0, m == 1, m == 2};
            derivativeB(la, lb, t.b, E[m], D[m]);
            expand(q, m == 0 ? D[0] : E[0], m == 1 ? D[1] : E[1], m == 2 ? D[2] : E[2], up, G + m * nab * nh1);
        }
        atPoints(q.L + 2, t, points, at, [&](int c, const V *R) {
            auto with = [&](int d, int ab, int m) {                     // e_m d_d
                const double *g = G + (d * nab + ab) * nh1;
                double s = 0;
                for (int h = 0; h < nh1; h++) s -= g[h] * low(R[UP[h][m]]);
                return s;
            };
            for (int ab = 0; ab < nab; ab++) {
                for (int k = 0; k < 3; k++) {
                    int l = (k + 1) % 3, m = (k + 2) % 3;
                    prim[k * nab + ab] = with(m, ab, l) - with(l, ab, m);
                }
                for (int e = 0; e < 6; e++) {
                    double s = 0;
                    for (int h = 0; h < nh; h++) s += H[ab * nh + h] * low(R[UP[UP[h][AXES[e][0]]][AXES[e][1]]]);
                    prim[(3 + e) * nab + ab] = s;
                }
            }
            for (int k = 0; k < 9; k++) q.contract(i, j, prim + k * nab, out + (9 * c + k) * q.size, 1);
        });
    });
}

// The potential of a density at some points and its second derivatives there, xx, xy, xz,
// yy, yz, zz: adds seven numbers for each. The trace of the latter is -4 pi times the
// density at the point.
API(void, potentialAt)(int ia, int ib, const double *D, int points, const double *at, double *out) {
    Pair q(ia, ib);
    int nh = NH(q.L);
    eachPrimitive(q, 0, 0, [&](int i, int j, const Product &t, const E1 *E) {
        double d[NAB];
        q.gather(i, j, D, d, 1);
        expandAll(q, t.a, E, 0);
        sumExpansions(q, d, 0);
        atPoints(q.L + 2, t, points, at, [&](int c, const V *R) {
            double *o = out + 7 * c;
            for (int h = 0; h < nh; h++) {
                o[0] += S0[h] * low(R[h]);
                for (int e = 0; e < 6; e++) o[1 + e] += S0[h] * low(R[UP[UP[h][AXES[e][0]]][AXES[e][1]]]);
            }
        });
    });
}

// Second moments xx, xy, xz, yy, yz, zz of a density: adds six numbers
API(void, secondMoments)(int ia, int ib, const double *D, double *out) {
    Pair q(ia, ib);
    eachPrimitive(q, 0, 0, [&](int i, int j, const Product &t, const E1 *E) {
        double d[NAB];
        q.gather(i, j, D, d, 1);
        expandAll(q, t.a, E, 0);
        sumExpansions(q, d, 0);
        auto S = [&](int x, int y, int z) { return x + y + z > q.L ? 0 : S0[tuv[x][y][z]]; };
        for (int e = 0; e < 6; e++) {
            int k = AXES[e][0], l = AXES[e][1], a[3] = {k == 0, k == 1, k == 2}, b[3] = {l == 0, l == 1, l == 2};
            out[e] += t.s * (t.P[k] * t.P[l] * S0[0] + t.P[k] * S(b[0], b[1], b[2]) + t.P[l] * S(a[0], a[1], a[2])
                + (k == l ? S0[0] / (2 * t.p) + 2 * S(2 * a[0], 2 * a[1], 2 * a[2]) : S(a[0] + b[0], a[1] + b[1], a[2] + b[2])));
        }
    });
}

// Potential of a density given by coefficients c of the fitting functions, at some points
API(void, fittedPotential)(const double *c, int points, const double *at, double *out) {
    V R[NH(LMAX)];
    memset(out, 0, sizeof(double) * points);
    for (int f = 0; f < nfit; f++) {
        const Fit &t = fits[f];
        const FitData &g = fitData[f];
        const double *C = xyz + 4 * t.atom;
        double scale[2];
        for (int k = 0; k < 2; k++) scale[k] = g.c[k] * 2 * PI / g.q[k] * pow(2 * g.q[k], -t.l);
        for (int p = 0; p < points; p++) {
            double x[3], r2 = 0;
            for (int k = 0; k < 3; k++) { x[k] = C[k] - at[3 * p + k]; r2 += x[k] * x[k]; }
            V X[3] = {D2::splat(x[0]), D2::splat(x[1]), D2::splat(x[2])};
            hermiteR(t.l, g.q, r2, X, scale, R);
            for (int m = 0; m < 2 * t.l + 1; m++) {
                const Solid &S = solid[t.l][m];
                V v = D2::splat(0);
                for (int x = 0; x < S.n; x++) v = D2::madd(D2::splat(S.c[x]), R[S.h[x]], v);
                out[p] += c[t.s0 + m] * low(v) + c[t.s1 + m] * high(v);
            }
        }
    }
}
