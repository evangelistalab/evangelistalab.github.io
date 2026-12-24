// What all integrals are made of.
//
// They follow the McMurchie-Davidson scheme. A product of two Gaussians is
// expanded in Hermite Gaussians at its center. A fitting function needs no
// expansion, because the solid harmonic S_lm applied to the gradient with respect
// to its center C gives
//     S_lm(d/dC) exp(-g|r-C|^2) = (2g)^l S_lm(r-C) exp(-g|r-C|^2),
// so its Hermite form is S_lm/(2g)^l. Every Coulomb integral then reduces to
// derivatives R_tuv of the Boys function F_0(a R^2).

static const int LAO = 6;                       // largest l of a basis function
static const int LAUX = 6;                      // largest l of a fitting function
static const int LPAIR = 2 * LAO;
static const int LMAX = LPAIR + 2 + LAUX;       // with two more for derivatives
constexpr int NH(int L) { return (L + 1) * (L + 2) * (L + 3) / 6; }     // Hermite functions up to degree L
static const int NAB = (2 * LAO + 1) * (2 * LAO + 1);                   // products of two shells

// ---------------------------------------------------------------- tables

// (t, u, v) triples in order of increasing degree, so that those of degree <= L
// are always the first NH(L)
static unsigned char TUV[NH(LMAX)][3];
static short tuv[LMAX + 1][LMAX + 1][LMAX + 1];
static short SUM[NH(LPAIR + 2)][NH(LAUX)];              // index of the sum of two triples
static short UP[NH(LPAIR + 2)][3];                      // index of a triple raised along an axis
static short rec1[NH(LMAX)], rec2[NH(LMAX)];            // R_{t+1} = X R_t + t R_{t-1}
static unsigned char recAxis[NH(LMAX)];
static double recN[NH(LMAX)];

// Real solid harmonics r^l Y_lm as polynomials, in the order m = 0, 1c, 1s, ...
struct Solid { int n; double c[28]; unsigned char p[28][3]; short h[28]; };
static Solid solid[LAUX + 1][2 * LAUX + 1];

// Second derivatives xx, xy, xz, yy, yz, zz: their axes, and the number of each
static const int AXES[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
static const int PAIR[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};

static const int BSTEP = 16, BEND = 36, BM = LMAX + 7;
static double boysTable[BEND * BSTEP + 2][BM + 1], expTable[BEND * BSTEP + 2], odd[LMAX + 1];  // 1 / (2m + 1)

static double fact(int n) { double f = 1; for (int i = 2; i <= n; i++) f *= i; return f; }
static double binom(int n, int k) { return fact(n) / (fact(k) * fact(n - k)); }

API(void, init)() {
    int n = 0;
    for (int L = 0; L <= LMAX; L++) for (int t = L; t >= 0; t--) for (int u = L - t; u >= 0; u--) {
        tuv[t][u][L - t - u] = n;
        TUV[n][0] = t; TUV[n][1] = u; TUV[n][2] = L - t - u;
        n++;
    }
    for (int a = 0; a < NH(LPAIR + 2); a++) for (int b = 0; b < NH(LAUX); b++) SUM[a][b] = tuv[TUV[a][0] + TUV[b][0]][TUV[a][1] + TUV[b][1]][TUV[a][2] + TUV[b][2]];
    for (int a = 0; a < NH(LPAIR + 2); a++) for (int q = 0; q < 3; q++) UP[a][q] = tuv[TUV[a][0] + (q == 0)][TUV[a][1] + (q == 1)][TUV[a][2] + (q == 2)];
    for (int h = 1; h < NH(LMAX); h++) {
        int t[3] = {TUV[h][0], TUV[h][1], TUV[h][2]}, ax = t[0] ? 0 : t[1] ? 1 : 2;
        recAxis[h] = ax;
        recN[h] = t[ax] - 1;
        t[ax]--;
        rec1[h] = tuv[t[0]][t[1]][t[2]];
        if (t[ax] > 0) { t[ax]--; rec2[h] = tuv[t[0]][t[1]][t[2]]; } else rec2[h] = 0;
    }
    for (int l = 0; l <= LAUX; l++) {
        int at = 0;
        for (int m = 0; m <= l; m++) {
            double norm = sqrt((m ? 2 : 1) * fact(l - m) / fact(l + m) * (2 * l + 1) / (4 * PI));
            for (int odd = 0; odd <= (m > 0); odd++) {
                double poly[LAUX + 1][LAUX + 1] = {{0}};        // coefficient of x^i y^j z^(l-i-j)
                for (int k = 0; 2 * k <= l - m; k++) {
                    double cz = (k % 2 ? -1 : 1) / (double)(1 << l) * binom(l, k) * binom(2 * l - 2 * k, l) * fact(l - 2 * k) / fact(l - 2 * k - m);
                    for (int i = 0; i <= k; i++) for (int j = 0; j <= k - i; j++) {
                        double cr = fact(k) / (fact(i) * fact(j) * fact(k - i - j));
                        for (int p = odd; p <= m; p += 2)
                            poly[2 * i + m - p][2 * j + p] += norm * cz * cr * binom(m, p) * ((p - odd) / 2 % 2 ? -1 : 1);
                    }
                }
                Solid &S = solid[l][at++];
                S.n = 0;
                for (int i = 0; i <= l; i++) for (int j = 0; j <= l - i; j++) if (fabs(poly[i][j]) > 1e-12) {
                    S.c[S.n] = poly[i][j];
                    S.p[S.n][0] = i; S.p[S.n][1] = j; S.p[S.n][2] = l - i - j;
                    S.h[S.n++] = tuv[i][j][l - i - j];
                }
            }
        }
    }
    for (int m = 0; m <= LMAX; m++) odd[m] = 1.0 / (2 * m + 1);
    for (int r = 0; r < BEND * BSTEP + 2; r++) {
        double T = (double)r / BSTEP, term = 1.0 / (2 * BM + 1), sum = term;
        for (int i = 1; term > 1e-17 * sum; i++) sum += term *= 2 * T / (2 * BM + 2 * i + 1);
        double ex = expTable[r] = exp(-T);
        boysTable[r][BM] = ex * sum;
        for (int m = BM - 1; m >= 0; m--) boysTable[r][m] = (2 * T * boysTable[r][m + 1] + ex) / (2 * m + 1);
    }
}

// ---------------------------------------------------------------- Boys function and R_tuv

// F_m(T) for m = 0..L, for two T at a time. Below BEND, F_L and exp(-T) come from
// their Taylor series around the nearest entry of a table, and the others by
// recursion down.
static void boys(int L, const double *T, V *F) {
    static const double inverse[] = {1, 1.0 / 2, 1.0 / 3, 1.0 / 4, 1.0 / 5, 1.0 / 6};
    if (T[0] < BEND && T[1] < BEND) {
        int r0 = (int)(T[0] * BSTEP + 0.5), r1 = (int)(T[1] * BSTEP + 0.5);
        V t = load(T), d = wasm_f64x2_sub(wasm_f64x2_make((double)r0 / BSTEP, (double)r1 / BSTEP), t);
        const double *a = boysTable[r0] + L, *b = boysTable[r1] + L;
        V f = wasm_f64x2_make(a[6], b[6]), e = D2::splat(1);
        for (int i = 5; i >= 0; i--) {
            V x = mul(d, D2::splat(inverse[i]));
            f = D2::madd(x, f, wasm_f64x2_make(a[i], b[i]));
            e = D2::madd(x, e, D2::splat(1));
        }
        e = mul(e, wasm_f64x2_make(expTable[r0], expTable[r1]));
        F[L] = f;
        V t2 = add(t, t);
        for (int m = L - 1; m >= 0; m--) F[m] = f = mul(D2::madd(t2, f, e), D2::splat(odd[m]));
        return;
    }
    double out[2][LMAX + 1];
    for (int k = 0; k < 2; k++) {
        if (T[k] < BEND) {
            double same[2] = {T[k], T[k]};
            boys(L, same, F);
            for (int m = 0; m <= L; m++) out[k][m] = low(F[m]);
        } else {
            double ex = T[k] < 100 ? exp(-T[k]) : 0, i2 = 0.5 / T[k];
            out[k][0] = 0.5 * sqrt(PI / T[k]);
            for (int m = 0; m < L; m++) out[k][m + 1] = ((2 * m + 1) * out[k][m] - ex) * i2;
        }
    }
    for (int m = 0; m <= L; m++) F[m] = wasm_f64x2_make(out[0][m], out[1][m]);
}

// Hermite Coulomb integrals R_tuv up to degree L, for two exponents at a time
static void hermiteR(int L, const double *alpha, double r2, const V *X, const double *scale, V *__restrict R) {
    double T[2] = {alpha[0] * r2, alpha[1] * r2};
    V F[LMAX + 1], f = load(scale), step = mul(D2::splat(-2), load(alpha));
    boys(L, T, F);
    for (int m = 0; m <= L; m++) { F[m] = mul(f, F[m]); f = mul(f, step); }
    R[0] = F[L];
    for (int n = L - 1; n >= 0; n--) {
        // From the highest entry down, so the lower ones that each needs still
        // hold the values of the previous order
        for (int h = NH(L - n) - 1; h > 0; h--)
            R[h] = D2::madd(X[recAxis[h]], R[rec1[h]], mul(D2::splat(recN[h]), R[rec2[h]]));
        R[0] = F[n];
    }
}

// ---------------------------------------------------------------- the molecule
//
// Basis functions come in groups: all contractions with the same l on one atom,
// with the offsets of the exponents and of the coefficients (contraction x
// primitive) in data. Fitting functions come as pairs of primitives with the same
// l on one atom, which start at s0 and s1.

struct Group { int atom, l, np, nc, start, exps, coefs, pad; };
struct Fit { int atom, l, s0, s1; };
struct FitData { double q[2], c[2]; };                  // exponents, coefficients

static const double *xyz;                               // x, y, z, charge of every atom
static int natom;
static const Group *group;
static const double *data;
static int naux, nfit;
static const Fit *fits;
static const FitData *fitData;
static const int *auxAtom;                              // first fitting function of every atom, and the end
static int necp;                                        // local parts of the core potentials:
static const double *ecp;                               // atom, exponent, coefficient

API(void, setMolecule)(int na, const double *atoms, const Group *g, const double *d, int nx, int nf, const Fit *f,
                       const FitData *fd, const int *aa, int ne, const double *ec) {
    natom = na; xyz = atoms; group = g; data = d; naux = nx; nfit = nf; fits = f; fitData = fd; auxAtom = aa;
    necp = ne; ecp = ec;
}

// ---------------------------------------------------------------- pairs of primitives

typedef double E1[LAO + 3][LAO + 3][2 * LAO + 6];       // E[i][j][t] along one axis

static void hermiteE(int la, int lb, double a, double b, double AB, E1 E) {
    double p = a + b, h = 0.5 / p, PA = -b / p * AB, PB = a / p * AB;
    for (int i = 0; i <= la; i++) for (int j = 0; j <= lb; j++) {
        double *e = E[i][j];
        int n = i + j;
        if (!n) { e[0] = exp(-a * b / p * AB * AB); continue; }
        const double *f = j ? E[i][j - 1] : E[i - 1][j];
        double x = j ? PB : PA;
        for (int t = 0; t <= n; t++) e[t] = (t ? h * f[t - 1] : 0) + (t < n ? x * f[t] : 0) + (t + 1 < n ? (t + 1) * f[t + 1] : 0);
    }
}

// d/dA of a Gaussian on A: x^i -> 2a x^(i+1) - i x^(i-1), for an E that already
// holds the given number of derivatives, so it is that much higher in degree
static void derivativeE(int la, int lb, double a, const E1 E, int before, E1 D) {
    for (int i = 0; i <= la; i++) for (int j = 0; j <= lb; j++) for (int t = 0; t <= i + j + 1 + before; t++)
        D[i][j][t] = 2 * a * E[i + 1][j][t] - (i && t < i + j + before ? i * E[i - 1][j][t] : 0);
}

// Two groups, with na x nb products of functions for each pair of contractions, and
// size products in all
struct Pair {
    const Group *A, *B;
    int na, nb, nab, L, size;
    bool apart;                                         // on different atoms
    double AB[3], r2;
    const double *ea, *eb, *ca, *cb, *RA, *RB;

    Pair(int ia, int ib) : A(group + ia), B(group + ib), na(2 * A->l + 1), nb(2 * B->l + 1), nab(na * nb), L(A->l + B->l),
        size(A->nc * B->nc * nab), apart(A->atom != B->atom), r2(0), ea(data + A->exps), eb(data + B->exps),
        ca(data + A->coefs), cb(data + B->coefs), RA(xyz + 4 * A->atom), RB(xyz + 4 * B->atom) {
        for (int k = 0; k < 3; k++) { AB[k] = RA[k] - RB[k]; r2 += AB[k] * AB[k]; }
    }

    // Is the product of primitives i and j negligible in all contractions?
    bool negligible(int i, int j) const {
        double a = ea[i], b = eb[j], ma = 0, mb = 0;
        for (int c = 0; c < A->nc; c++) { double x = fabs(ca[c * A->np + i]); if (x > ma) ma = x; }
        for (int c = 0; c < B->nc; c++) { double x = fabs(cb[c * B->np + j]); if (x > mb) mb = x; }
        return ma * mb * exp(-a * b / (a + b) * r2) < 1e-12;
    }

    // use(c, from, to) for the contractions of primitives i and j, with their
    // coefficient, for each row of products (nb of width w) in a primitive block and
    // in a contracted one, where each function of A has a row of some products
    template <class F> void contractions(int i, int j, int w, int row, F use) const {
        for (int x = 0; x < A->nc; x++) for (int y = 0; y < B->nc; y++) {
            double c = ca[x * A->np + i] * cb[y * B->np + j];
            if (c != 0) for (int m = 0; m < na; m++) use(c, m * nb * w, ((x * na + m) * row + y * nb) * w);
        }
    }
    // Add a primitive block (nab x w) to a contracted one, and the reverse for a density
    void contract(int i, int j, const double *prim, double *block, int w, int row = 0) const {
        contractions(i, j, w, row ? row : B->nc * nb, [&](double c, int p, int b) { axpy(c, prim + p, block + b, nb * w); });
    }
    void gather(int i, int j, const double *block, double *prim, int w) const {
        memset(prim, 0, sizeof(double) * nab * w);
        contractions(i, j, w, B->nc * nb, [&](double c, int p, int b) { axpy(c, block + b, prim + p, nb * w); });
    }
};

// Number of significant primitive pairs, to share out the work
API(int, countPrimitives)(int ia, int ib) {
    Pair q(ia, ib);
    int n = 0;
    for (int i = 0; i < q.A->np; i++) for (int j = 0; j < q.B->np; j++) n += !q.negligible(i, j);
    return n;
}

// A product of two primitives: their exponents, the sum p, (pi/p)^(3/2), its center
struct Product { double a, b, p, s, P[3]; };

// use(i, j, t, E) for every pair of primitives that counts, with the coefficients E
// along each axis for powers up to l + da on A and l + db on B
template <class F> static inline void eachPrimitive(const Pair &q, int da, int db, F use) {
    static E1 E[3];
    for (int i = 0; i < q.A->np; i++) for (int j = 0; j < q.B->np; j++) {
        if (q.negligible(i, j)) continue;
        Product t;
        t.a = q.ea[i]; t.b = q.eb[j]; t.p = t.a + t.b; t.s = pow(PI / t.p, 1.5);
        for (int k = 0; k < 3; k++) {
            t.P[k] = (t.a * q.RA[k] + t.b * q.RB[k]) / t.p;
            hermiteE(q.A->l + da, q.B->l + db, t.a, t.b, q.AB[k], E[k]);
        }
        use(i, j, t, E);
    }
}

// ---------------------------------------------------------------- expansions

// The Hermite expansions of the products of two primitives (nab x functions), and if
// the atoms are apart their derivatives by A: x, y, z, and the six second ones
static double H0[NAB * NH(LPAIR)], H1[3 * NAB * NH(LPAIR + 1)], H2[6 * NAB * NH(LPAIR + 2)];

// One set of them, from the coefficients along each axis, which hold d derivatives
static void expand(const Pair &q, const E1 &Ex, const E1 &Ey, const E1 &Ez, const int *d, double *__restrict out) {
    int nh = NH(q.L + d[0] + d[1] + d[2]);
    memset(out, 0, sizeof(double) * q.nab * nh);
    for (int m = 0; m < q.na; m++) for (int k = 0; k < q.nb; k++, out += nh) {
        const Solid &A = solid[q.A->l][m], &B = solid[q.B->l][k];
        for (int x = 0; x < A.n; x++) for (int y = 0; y < B.n; y++) {
            const unsigned char *u = A.p[x], *v = B.p[y];
            const double *ex = Ex[u[0]][v[0]], *ey = Ey[u[1]][v[1]], *ez = Ez[u[2]][v[2]];
            int n0 = u[0] + v[0] + d[0], n1 = u[1] + v[1] + d[1], n2 = u[2] + v[2] + d[2];
            double c = A.c[x] * B.c[y];
            for (int t0 = 0; t0 <= n0; t0++) {
                double c0 = c * ex[t0];
                if (c0 == 0) continue;
                for (int t1 = 0; t1 <= n1; t1++) {
                    double c1 = c0 * ey[t1];
                    if (c1 == 0) continue;
                    const short *ix = tuv[t0][t1];
                    for (int t2 = 0; t2 <= n2; t2++) out[ix[t2]] += c1 * ez[t2];
                }
            }
        }
    }
}

// With derivatives up to an order, which E must allow for on A
static void expandAll(const Pair &q, double a, const E1 *E, int order) {
    static E1 D1[3], D2nd[3];
    static const int none[3] = {0, 0, 0};
    int la = q.A->l, lb = q.B->l;
    expand(q, E[0], E[1], E[2], none, H0);
    if (!q.apart || order < 1) return;
    for (int k = 0; k < 3; k++) derivativeE(la + (order > 1), lb, a, E[k], 0, D1[k]);
    for (int k = 0; k < 3; k++) {
        int d[3] = {k == 0, k == 1, k == 2};
        expand(q, k == 0 ? D1[0] : E[0], k == 1 ? D1[1] : E[1], k == 2 ? D1[2] : E[2], d, H1 + k * q.nab * NH(q.L + 1));
    }
    if (order < 2) return;
    for (int k = 0; k < 3; k++) derivativeE(la, lb, a, D1[k], 1, D2nd[k]);
    for (int e = 0; e < 6; e++) {
        int d[3] = {0, 0, 0};
        d[AXES[e][0]]++; d[AXES[e][1]]++;
        const E1 *by[3];
        for (int k = 0; k < 3; k++) by[k] = d[k] == 0 ? E + k : d[k] == 1 ? D1 + k : D2nd + k;
        expand(q, *by[0], *by[1], *by[2], d, H2 + e * q.nab * NH(q.L + 2));
    }
}
