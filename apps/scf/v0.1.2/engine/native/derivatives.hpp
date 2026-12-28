// First and second derivatives of the integrals by the positions of the atoms.
//
// An integral depends on the centers A and B of the two basis functions and, for a
// Coulomb operator, on a third one, C. The derivatives by A come from those of the
// Gaussians on A. Moving A and B together, T = d/dA + d/dB, raises the degree of the
// Hermite functions, and d/dC = -T. So d/dB = T - d/dA. A gradient is (3 atoms), a
// Hessian (3 atoms) x (3 atoms).

struct First { double A[3], T[3]; };
struct Second { double AA[3][3], AT[3][3], TT[3][3]; };

static void addFirst(double *grad, const Pair &q, int C, const First &f) {
    for (int k = 0; k < 3; k++) {
        grad[3 * q.A->atom + k] += f.A[k];
        grad[3 * q.B->atom + k] += f.T[k] - f.A[k];
        if (C >= 0) grad[3 * C + k] -= f.T[k];
    }
}

static void addSecond(double *hess, const Pair &q, int C, const Second &s) {
    int n = 3 * natom, A = 3 * q.A->atom, B = 3 * q.B->atom;
    for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
        double aa = s.AA[k][l], at = s.AT[k][l], ta = s.AT[l][k], tt = s.TT[k][l];
        auto put = [&](int X, int Y, double v) { hess[(X + k) * n + Y + l] += v; };
        put(A, A, aa);
        put(A, B, at - aa);
        put(B, A, ta - aa);
        put(B, B, tt - at - ta + aa);
        if (C < 0) continue;
        put(A, 3 * C, -at);
        put(3 * C, A, -ta);
        put(B, 3 * C, at - tt);
        put(3 * C, B, ta - tt);
        put(3 * C, 3 * C, tt);
    }
}

// From integrals X (m rows) with the Hermite functions up to degree L + 1 or L + 2,
// and as many rows of the expansions h, h1 and h2
static First firstFrom(int m, const Pair &q, const double *h, const double *h1, const double *X) {
    int nh = NH(q.L), nh1 = NH(q.L + 1);
    First f;
    for (int k = 0; k < 3; k++) {
        f.T[k] = 0;
        for (int r = 0; r < m; r++) for (int t = 0; t < nh; t++) f.T[k] += h[r * nh + t] * X[r * nh1 + UP[t][k]];
        f.A[k] = q.apart ? dot(h1 + k * m * nh1, X, m * nh1) : 0;
    }
    return f;
}

static Second secondFrom(int m, const Pair &q, const double *h, const double *h1, const double *h2, const double *X) {
    int nh = NH(q.L), nh1 = NH(q.L + 1), nh2 = NH(q.L + 2);
    Second s = {};
    for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
        for (int r = 0; r < m; r++) for (int t = 0; t < nh; t++) s.TT[k][l] += h[r * nh + t] * X[r * nh2 + UP[UP[t][k]][l]];
        if (!q.apart) continue;
        for (int r = 0; r < m; r++) for (int t = 0; t < nh1; t++) s.AT[k][l] += h1[(k * m + r) * nh1 + t] * X[r * nh2 + UP[t][l]];
        s.AA[k][l] = dot(h2 + PAIR[k][l] * m * nh2, X, m * nh2);
    }
    return s;
}

// The expansions H0, H1 and H2 summed with a density d for each product
static double S0[NH(LPAIR)], S1[3 * NH(LPAIR + 1)], S2[6 * NH(LPAIR + 2)];
static void sumExpansions(const Pair &q, const double *d, int order) {
    auto sum = [&](int count, int nh, const double *H, double *S) {
        memset(S, 0, sizeof(double) * count * nh);
        for (int k = 0; k < count; k++) for (int ab = 0; ab < q.nab; ab++) axpy(d[ab], H + (k * q.nab + ab) * nh, S + k * nh, nh);
    };
    sum(1, NH(q.L), H0, S0);
    if (q.apart) sum(3, NH(q.L + 1), H1, S1);
    if (q.apart && order > 1) sum(6, NH(q.L + 2), H2, S2);
}

// ---------------------------------------------------------------- one-electron integrals
//
// Contracted with blocks of a density D and of the energy-weighted density W

// grad += sum D d(T + V) - W dS
API(void, oneElectronGradient)(int ia, int ib, const double *D, const double *W, double *grad) {
    Pair q(ia, ib);
    int nh1 = NH(q.L + 1);
    Scope scope;
    double *pot = temp<double>(nh1), *by = temp<double>(nh1 * natom), d[NAB], w[NAB];
    eachPrimitive(q, 1, 2, [&](int i, int j, const Product &t, const E1 *E) {
        q.gather(i, j, D, d, 1);
        q.gather(i, j, W, w, 1);
        expandAll(q, t.a, E, 1);
        sumExpansions(q, d, 1);
        potential(q.L + 1, t, pot, by);
        for (int c = 0; c < natom; c++) addFirst(grad, q, c, firstFrom(1, q, S0, S1, by + c * nh1));
        if (!q.apart) return;
        First f = {};
        for (int ab = 0; ab < q.nab; ab++) eachTerm(q, ab, [&](double c, const unsigned char *u, const unsigned char *v) {
            Axes x(E, t, u, v, 1);
            for (int k = 0; k < 3; k++) {
                int e[3] = {k == 0, k == 1, k == 2};
                f.A[k] += t.s * c * (d[ab] * x.kinetic(e) - w[ab] * x.overlap(e));
            }
        });
        addFirst(grad, q, -1, f);
    });
}

// hess += sum D d2(T + V) - W d2 S
API(void, oneElectronHessian)(int ia, int ib, const double *D, const double *W, double *hess) {
    Pair q(ia, ib);
    int nh2 = NH(q.L + 2);
    Scope scope;
    double *pot = temp<double>(nh2), *by = temp<double>(nh2 * natom), d[NAB], w[NAB];
    eachPrimitive(q, 2, 2, [&](int i, int j, const Product &t, const E1 *E) {
        q.gather(i, j, D, d, 1);
        q.gather(i, j, W, w, 1);
        expandAll(q, t.a, E, 2);
        sumExpansions(q, d, 2);
        potential(q.L + 2, t, pot, by);
        for (int c = 0; c < natom; c++) addSecond(hess, q, c, secondFrom(1, q, S0, S1, S2, by + c * nh2));
        if (!q.apart) return;
        Second s = {};
        for (int ab = 0; ab < q.nab; ab++) eachTerm(q, ab, [&](double c, const unsigned char *u, const unsigned char *v) {
            Axes x(E, t, u, v, 2);
            for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
                int e[3] = {(k == 0) + (l == 0), (k == 1) + (l == 1), (k == 2) + (l == 2)};
                s.AA[k][l] += t.s * c * (d[ab] * x.kinetic(e) - w[ab] * x.overlap(e));
            }
        });
        addSecond(hess, q, -1, s);
    });
}

// The derivatives themselves, in 9 + 3 atoms blocks: by A of the overlap, the kinetic
// energy and the potential (x, y, z of each), then for each atom C the T derivative of
// the potential of C
API(void, oneElectronDerivative)(int ia, int ib, double *out) {
    Pair q(ia, ib);
    int nh = NH(q.L), nh1 = NH(q.L + 1), nab = q.nab, count = 9 + 3 * natom;
    Scope scope;
    double *pot = temp<double>(nh1), *by = temp<double>(nh1 * natom), *prim = temp<double>(count * nab);
    memset(out, 0, sizeof(double) * count * q.size);
    eachPrimitive(q, 1, 2, [&](int i, int j, const Product &t, const E1 *E) {
        expandAll(q, t.a, E, 1);
        potential(q.L + 1, t, pot, by);
        memset(prim, 0, sizeof(double) * count * nab);
        for (int ab = 0; ab < nab; ab++) {
            for (int k = 0; k < 3; k++) {
                for (int c = 0; c < natom; c++) for (int h = 0; h < nh; h++) prim[(9 + 3 * c + k) * nab + ab] += H0[ab * nh + h] * by[c * nh1 + UP[h][k]];
                if (q.apart) prim[(6 + k) * nab + ab] = dot(H1 + (k * nab + ab) * nh1, pot, nh1);
            }
            if (q.apart) eachTerm(q, ab, [&](double c, const unsigned char *u, const unsigned char *v) {
                Axes x(E, t, u, v, 1);
                for (int k = 0; k < 3; k++) {
                    int e[3] = {k == 0, k == 1, k == 2};
                    prim[k * nab + ab] += t.s * c * x.overlap(e);
                    prim[(3 + k) * nab + ab] += t.s * c * x.kinetic(e);
                }
            });
        }
        for (int k = 0; k < count; k++) q.contract(i, j, prim + k * nab, out + k * q.size, 1);
    });
}

// out (3 x 3 atoms) += sum D d(mu|r|nu), for x, y, z of r
API(void, dipoleDerivative)(int ia, int ib, const double *D, double *out) {
    Pair q(ia, ib);
    int nh = NH(q.L), nh1 = NH(q.L + 1), n = 3 * natom;
    eachPrimitive(q, 1, 0, [&](int i, int j, const Product &t, const E1 *E) {
        double d[NAB];
        q.gather(i, j, D, d, 1);
        expandAll(q, t.a, E, 1);
        for (int ab = 0; ab < q.nab; ab++) for (int l = 0; l < 3; l++) {
            // Moving both functions moves the overlap along
            out[l * n + 3 * q.B->atom + l] += d[ab] * t.s * H0[ab * nh];
            if (!q.apart) continue;
            const double *h = H1 + (l * q.nab + ab) * nh1;
            for (int k = 0; k < 3; k++) {
                double g = d[ab] * t.s * (t.P[k] * h[0] + h[1 + k]);
                out[k * n + 3 * q.A->atom + l] += g;
                out[k * n + 3 * q.B->atom + l] -= g;
            }
        }
    });
}

// ---------------------------------------------------------------- three-center integrals

// use(c, X) for each atom c: X (nab x functions up to degree q.L + order), the integrals
// F with its fitting functions contracted with the two-electron density G. Before that,
// first(i, j, F) for each pair of primitives
template <class F, class U> static void eachFitAtom(const Pair &q, int order, const double *G, F use, U first) {
    int nh = NH(q.L + order), nab = q.nab;
    Scope scope;
    double *I = temp<double>((double)nh * naux), *T = temp<double>((double)nab * naux), *X = temp<double>(nab * nh);
    eachPrimitive(q, order, 0, [&](int i, int j, const Product &t, const E1 *E) {
        q.gather(i, j, G, T, naux);
        expandAll(q, t.a, E, order);
        hermiteFit(q.L + order, t.p, t.P, I);
        first(i, j, I);
        for (int c = 0; c < natom; c++) {
            int p0 = auxAtom[c], np = auxAtom[c + 1] - p0;
            if (nab < 3) {
                for (int ab = 0; ab < nab; ab++) for (int h = 0; h < nh; h++) X[ab * nh + h] = dot(T + ab * naux + p0, I + h * naux + p0, np);
            } else {
                memset(X, 0, sizeof(double) * nab * nh);
                multiply<double>(nab, np, nh, 1, T + p0, naux, 1, I + p0, 1, naux, X, nh);
            }
            use(c, X);
        }
    });
}

// grad += sum G_(mu nu)^P d(mu nu|P) and hess += sum G_(mu nu)^P d2(mu nu|P), contracting
// G directly with the derivatives, one pair of primitives at a time
API(void, threeCenterGradient)(int ia, int ib, const double *G, double *grad) {
    Pair q(ia, ib);
    eachFitAtom(q, 1, G, [&](int c, const double *X) { addFirst(grad, q, c, firstFrom(q.nab, q, H0, H1, X)); }, [](int, int, const double *) {});
}
// For the Hessian also the first derivatives themselves, summed with coefficients c of the
// fitting functions, by A and then T for the functions of each atom, along x, y, z: potential
// (3 + 3 atoms blocks); and summed with a density D of the products: density (6 x naux), by A and T.
// Those by A are zero if A = B.
API(void, threeCenterHessian)(int ia, int ib, const double *G, const double *D, const double *c, double *hess, double *potential, double *density) {
    Pair q(ia, ib);
    int nh = NH(q.L), nh1 = NH(q.L + 1), nab = q.nab, count = 3 + 3 * natom;
    Scope scope;
    double *v = temp<double>(natom * nh1), *all = temp<double>(nh1), *prim = temp<double>(count * nab), d[NAB];
    memset(potential, 0, sizeof(double) * count * q.size);
    memset(density, 0, sizeof(double) * 6 * naux);
    eachFitAtom(q, 2, G, [&](int atom, const double *X) { addSecond(hess, q, atom, secondFrom(nab, q, H0, H1, H2, X)); }, [&](int i, int j, const double *I) {
        memset(all, 0, sizeof(double) * nh1);
        for (int C = 0; C < natom; C++) for (int h = 0; h < nh1; h++)
            all[h] += v[C * nh1 + h] = dot(I + h * naux + auxAtom[C], c + auxAtom[C], auxAtom[C + 1] - auxAtom[C]);
        memset(prim, 0, sizeof(double) * count * nab);
        for (int k = 0; k < 3; k++) for (int ab = 0; ab < nab; ab++) {
            if (q.apart) prim[k * nab + ab] = dot(H1 + (k * nab + ab) * nh1, all, nh1);
            for (int C = 0; C < natom; C++) {
                double s = 0;
                for (int h = 0; h < nh; h++) s += H0[ab * nh + h] * v[C * nh1 + UP[h][k]];
                prim[(3 + 3 * C + k) * nab + ab] = s;
            }
        }
        for (int k = 0; k < count; k++) q.contract(i, j, prim + k * nab, potential + k * q.size, 1);
        q.gather(i, j, D, d, 1);
        sumExpansions(q, d, 1);
        int up[NH(LPAIR + 1)], same[NH(LPAIR + 1)];
        for (int h = 0; h < nh1; h++) same[h] = h;
        for (int k = 0; k < 3; k++) {
            if (q.apart) combine(nh1, S1 + k * nh1, same, I, naux, density + k * naux, naux);
            for (int h = 0; h < nh; h++) up[h] = UP[h][k];
            combine(nh, S0, up, I, naux, density + (3 + k) * naux, naux);
        }
    });
}

// Add the first derivatives themselves, times a factor, along x, y, z: by A if k0 = 0
// (when the atoms are apart), and T if k0 = 3. Each is a block, with a row of some
// products x fitting functions for each function of A.
static void addDerivative(const Pair &q, int k0, int k1, double factor, double *out, size_t block, int row) {
    int nh = NH(q.L), nh1 = NH(q.L + 1), nab = q.nab;
    Scope scope;
    double *F = temp<double>((double)nh1 * naux), *T = temp<double>((double)nab * naux);
    eachPrimitive(q, 1, 0, [&](int i, int j, const Product &t, const E1 *E) {
        expandAll(q, t.a, E, 1);
        hermiteFit(q.L + 1, t.p, t.P, F);
        for (int k = k0; k < k1; k++) {
            memset(T, 0, sizeof(double) * nab * naux);
            for (int ab = 0; ab < nab; ab++) {
                double c[NH(LPAIR + 1)];
                int ix[NH(LPAIR + 1)], n = 0;
                const double *h = k < 3 ? H1 + (k * nab + ab) * nh1 : H0 + ab * nh;
                for (int e = 0; e < (k < 3 ? nh1 : nh); e++) if (h[e] != 0) { c[n] = factor * h[e]; ix[n++] = k < 3 ? e : UP[e][k - 3]; }
                combine(n, c, ix, F, naux, T + ab * naux, naux);
            }
            q.contract(i, j, T, out + (k - k0) * block, naux, row);
        }
    });
}

// Three blocks for a group and all n functions: by the first one only. When both are on
// one atom each gets half of T, so that the two orders of a product add up to it.
API(void, firstDerivative)(int ia, int groups, int n, double *out) {
    size_t block = (size_t)(2 * group[ia].l + 1) * group[ia].nc * n * naux;
    memset(out, 0, sizeof(double) * 3 * block);
    for (int ib = 0; ib < groups; ib++) {
        Pair q(ia, ib);
        double *at = out + (size_t)q.B->start * naux;
        if (q.apart) addDerivative(q, 0, 3, 1, at, block, n);
        else addDerivative(q, 3, 6, 0.5, at, block, n);
    }
}

// ---------------------------------------------------------------- the metric

// Derivatives of (P|Q) by the center of P: 3 x naux x naux
API(void, metricDerivative)(double omega, double *out) {
    memset(out, 0, sizeof(double) * 3 * naux * naux);
    eachFit(omega, 1, [&](int, int P, double c, int h, const double *H) {
        for (int e = 0; e < 3; e++) axpy(c, H + UP[h][e] * naux, out + (e * naux + P) * naux, naux);
    });
}

// grad += 1/2 sum_PQ G_PQ d(P|Q) and hess += 1/2 sum_PQ G_PQ d2(P|Q), for symmetric G
API(void, metricGradient)(double omega, const double *G, double *grad) {
    eachFit(omega, 1, [&](int A, int P, double c, int h, const double *H) {
        for (int e = 0; e < 3; e++) grad[3 * A + e] += c * dot(H + UP[h][e] * naux, G + P * naux, naux);
    });
}
API(void, metricHessian)(double omega, const double *G, double *hess) {
    int n = 3 * natom;
    eachFit(omega, 2, [&](int A, int P, double c, int h, const double *H) {
        for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
            const double *d2 = H + UP[UP[h][k]][l] * naux, *g = G + P * naux;
            for (int C = 0; C < natom; C++) {
                if (C == A) continue;
                int p0 = auxAtom[C];
                double s = 0.5 * c * dot(d2 + p0, g + p0, auxAtom[C + 1] - p0);
                hess[(3 * A + k) * n + 3 * A + l] += s;
                hess[(3 * C + k) * n + 3 * C + l] += s;
                hess[(3 * A + k) * n + 3 * C + l] -= s;
                hess[(3 * C + k) * n + 3 * A + l] -= s;
            }
        }
    });
}
