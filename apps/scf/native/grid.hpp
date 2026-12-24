// Basis functions, densities and potentials at the points of a block of the grid. phi
// holds nf functions x np points for each quantity: values, x, y, z derivatives, the
// six second derivatives (AXES), and the ten third ones. With gga, densities rho and
// potentials f have 4 x np numbers for each spin, for the density and its gradient;
// otherwise np. Orbitals are O (nf x no), with values psi (no x np for each quantity).

// Third derivatives, and the numbers of those by one axis and a pair
static const int THIRD[10][3] = {{0, 0, 0}, {0, 0, 1}, {0, 0, 2}, {0, 1, 1}, {0, 1, 2}, {0, 2, 2}, {1, 1, 1}, {1, 1, 2}, {1, 2, 2}, {2, 2, 2}};
static const int BY_PAIR[3][6] = {{0, 1, 2, 3, 4, 5}, {1, 3, 4, 6, 7, 8}, {2, 4, 5, 7, 8, 9}};

// Exponentials of -a x for x >= 0, two at a time: 2^k e^r with |r| < ln2 / 2
static void decay(int n, double a, const double *x, double *__restrict out) {
    static const double c[] = {1.0 / 479001600, 1.0 / 39916800, 1.0 / 3628800, 1.0 / 362880, 1.0 / 40320, 1.0 / 5040, 1.0 / 720, 1.0 / 120, 1.0 / 24, 1.0 / 6, 0.5, 1, 1};
    const V log2e = D2::splat(1.4426950408889634), least = D2::splat(-60);
    const V ln2a = D2::splat(-0.693147180369123816490), ln2b = D2::splat(-1.90821492927058770002e-10);
    int k = 0;
    auto two = [&](V t) {
        V m = wasm_f64x2_nearest(mul(t, log2e)), k = wasm_i64x2_extend_low_i32x4(wasm_i32x4_trunc_sat_f64x2_zero(m));
        V r = D2::madd(m, ln2b, D2::madd(m, ln2a, t)), e = D2::splat(c[0]);
        for (int i = 1; i < 13; i++) e = D2::madd(e, r, D2::splat(c[i]));
        V power = wasm_i64x2_shl(wasm_i64x2_add(k, wasm_i64x2_const(1023, 1023)), 52);
        return wasm_v128_and(mul(e, power), wasm_f64x2_gt(t, least));
    };
    for (; k + 1 < n; k += 2) store(out + k, two(mul(D2::splat(-a), load(x + k))));
    if (k < n) out[k] = low(two(D2::splat(-a * x[k])));
}

// Values of some groups, and their derivatives up to an order, at n points: a row per
// function, in the order given. Rows of the k-th quantity start at out + k * stride.
API(void, evaluate)(int ng, const int *list, int n, const double *x, const double *y, const double *z, int order,
                    double *__restrict out, int stride) {
    Scope scope;
    double *dx[3], *r2 = temp<double>(n), *pw[3][LAO + 1], *g[4];
    for (int k = 0; k < 3; k++) { dx[k] = temp<double>(n); for (int i = 0; i <= LAO; i++) pw[k][i] = temp<double>(n); }
    for (int k = 0; k < 4; k++) g[k] = temp<double>(n);
    const double *at[3] = {x, y, z};
    int row = 0, nq = order == 0 ? 1 : order == 1 ? 4 : order == 2 ? 10 : 20;
    for (int e = 0; e < ng; e++) {
        const Group &G = group[list[e]];
        const double *R = xyz + 4 * G.atom, *ex = data + G.exps, *co = data + G.coefs;
        int l = G.l;
        memset(r2, 0, sizeof(double) * n);
        for (int k = 0; k < 3; k++) for (int i = 0; i < n; i++) {
            dx[k][i] = at[k][i] - R[k];
            r2[i] += dx[k][i] * dx[k][i];
            pw[k][0][i] = 1;
            for (int t = 1; t <= l; t++) pw[k][t][i] = pw[k][t - 1][i] * dx[k][i];
        }
        Scope inner;
        double *ang = zeroed<double>((double)(2 * l + 1) * nq * n);
        for (int m = 0; m < 2 * l + 1; m++) for (int t = 0; t < solid[l][m].n; t++) for (int k = 0; k < nq; k++) {
            const Solid &S = solid[l][m];
            double c = S.c[t];
            int p[3] = {S.p[t][0], S.p[t][1], S.p[t][2]}, one = k - 1;
            const int *by = k < 4 ? &one : k < 10 ? AXES[k - 4] : THIRD[k - 10];
            for (int u = 0; u < (k == 0 ? 0 : k < 4 ? 1 : k < 10 ? 2 : 3) && c != 0; u++) c *= p[by[u]]--;
            if (c == 0) continue;
            const double *__restrict a = pw[0][p[0]], *__restrict b = pw[1][p[1]], *__restrict d = pw[2][p[2]];
            double *__restrict o = ang + (m * nq + k) * n;
            for (int i = 0; i < n; i++) o[i] += c * a[i] * b[i] * d[i];
        }
        double *ep = temp<double>((double)G.np * n);
        for (int k = 0; k < G.np; k++) decay(n, ex[k], r2, ep + k * n);
        for (int c = 0; c < G.nc; c++) {
            // Radial part, and (1/r) d/dr of it up to three times
            for (int o = 0; o <= order; o++) memset(g[o], 0, sizeof(double) * n);
            for (int k = 0; k < G.np; k++) {
                double w = co[c * G.np + k];
                if (w != 0) for (int o = 0; o <= order; o++, w *= -2 * ex[k]) axpy(w, ep + k * n, g[o], n);
            }
            for (int m = 0; m < 2 * l + 1; m++, row++) {
                const double *__restrict a = ang + m * nq * n;
                double *o = out + row * n;
                for (int i = 0; i < n; i++) o[i] = a[i] * g[0][i];
                if (order > 0) for (int k = 0; k < 3; k++) {
                    double *__restrict v = o + (k + 1) * stride;
                    const double *__restrict b = a + (k + 1) * n, *__restrict d = dx[k];
                    for (int i = 0; i < n; i++) v[i] = b[i] * g[0][i] + a[i] * d[i] * g[1][i];
                }
                if (order > 1) for (int k = 0; k < 6; k++) {
                    int u = AXES[k][0], w = AXES[k][1];
                    double *__restrict v = o + (k + 4) * stride, same = u == w;
                    const double *__restrict au = a + (u + 1) * n, *__restrict aw = a + (w + 1) * n;
                    const double *__restrict b = a + (k + 4) * n, *__restrict du = dx[u], *__restrict dw = dx[w];
                    for (int i = 0; i < n; i++)
                        v[i] = b[i] * g[0][i] + (au[i] * dw[i] + aw[i] * du[i] + same * a[i]) * g[1][i] + a[i] * du[i] * dw[i] * g[2][i];
                }
                if (order > 2) for (int k = 0; k < 10; k++) {
                    int u = THIRD[k][0], w = THIRD[k][1], t = THIRD[k][2];
                    double *__restrict v = o + (k + 10) * stride, uw = u == w, ut = u == t, wt = w == t;
                    const double *__restrict b = a + (k + 10) * n, *du = dx[u], *dw = dx[w], *dt = dx[t];
                    const double *au = a + (u + 1) * n, *aw = a + (w + 1) * n, *at = a + (t + 1) * n;
                    const double *auw = a + (4 + PAIR[u][w]) * n, *aut = a + (4 + PAIR[u][t]) * n, *awt = a + (4 + PAIR[w][t]) * n;
                    for (int i = 0; i < n; i++)
                        v[i] = b[i] * g[0][i]
                            + (auw[i] * dt[i] + aut[i] * dw[i] + awt[i] * du[i] + au[i] * wt + aw[i] * ut + at[i] * uw) * g[1][i]
                            + (au[i] * dw[i] * dt[i] + aw[i] * du[i] * dt[i] + at[i] * du[i] * dw[i]
                                + a[i] * (uw * dt[i] + ut * dw[i] + wt * du[i])) * g[2][i]
                            + a[i] * du[i] * dw[i] * dt[i] * g[3][i];
                }
            }
        }
    }
}

// ---------------------------------------------------------------- energy and gradient

// psi += the orbitals from the functions, for one quantity
static void orbitalsAt(int nf, int np, int no, const double *O, const double *phi, double *psi) {
    multiply<double>(no, nf, np, 1, O, 1, no, phi, np, 1, psi, np);
}

// Density of one spin
API(void, density)(int nf, int np, int no, const double *O, const double *phi, int gga, double *__restrict rho) {
    memset(rho, 0, sizeof(double) * np * (gga ? 4 : 1));
    if (!no) return;
    Scope scope;
    double *psi = zeroed<double>((double)no * np);
    orbitalsAt(nf, np, no, O, phi, psi);
    for (int i = 0; i < no; i++) for (int k = 0; k < np; k++) rho[k] += psi[i * np + k] * psi[i * np + k];
    if (!gga) return;
    double *Y = zeroed<double>((double)nf * np);                // D phi
    multiply<double>(nf, no, np, 1, O, no, 1, psi, np, 1, Y, np);
    for (int d = 1; d < 4; d++) for (int m = 0; m < nf; m++) {
        const double *__restrict a = Y + m * np, *__restrict b = phi + (d * nf + m) * np;
        double *__restrict r = rho + d * np;
        for (int k = 0; k < np; k++) r[k] += 2 * a[k] * b[k];
    }
}

// v = sum_d f_d dphi/dd for one function, times 1 or, for the first term, f0 phi times half
template <class T> static inline void alongGradient(int np, const double *f, const T *phi, int stride, T *__restrict v) {
    const T *__restrict x = phi + stride, *__restrict y = x + stride, *__restrict z = y + stride;
    const double *__restrict fx = f + np, *__restrict fy = fx + np, *__restrict fz = fy + np;
    for (int k = 0; k < np; k++) v[k] += (T)fx[k] * x[k] + (T)fy[k] * y[k] + (T)fz[k] * z[k];
}

// V += half of the potential matrix, to be added to its transpose
API(void, potentialMatrix)(int single, int nf, int np, const double *phi, int gga, const double *f, double *V) {
    Scope scope;
    double *Z = temp<double>((double)nf * np);
    for (int m = 0; m < nf; m++) {
        double *__restrict z = Z + m * np;
        const double *__restrict a = phi + m * np;
        for (int k = 0; k < np; k++) z[k] = 0.5 * f[k] * a[k];
        if (gga) alongGradient(np, f, a, nf * np, z);
    }
    if (single) multiply<float>(nf, np, nf, 1, Z, np, 1, phi, 1, np, V, nf);
    else multiply<double>(nf, np, nf, 1, Z, np, 1, phi, 1, np, V, nf);
}

// Derivative of the exchange-correlation energy with respect to moving each function:
// out (nf x 3), for phi with derivatives one order higher
API(void, potentialGradient)(int nf, int np, int no, const double *O, const double *phi, int gga, const double *f, double *out) {
    if (!no) return;
    Scope scope;
    int stride = nf * np;
    double *psi = zeroed<double>((double)no * np), *X = zeroed<double>(stride), *Y = zeroed<double>(stride);
    orbitalsAt(nf, np, no, O, phi, psi);
    multiply<double>(nf, no, np, 1, O, no, 1, psi, np, 1, X, np);
    if (gga) {                                                  // Y = D (f . grad phi)
        double *Z = zeroed<double>(stride);
        for (int m = 0; m < nf; m++) alongGradient(np, f, phi + m * np, stride, Z + m * np);
        memset(psi, 0, sizeof(double) * no * np);
        orbitalsAt(nf, np, no, O, Z, psi);
        multiply<double>(nf, no, np, 1, O, no, 1, psi, np, 1, Y, np);
    }
    for (int m = 0; m < nf; m++) {
        const double *__restrict x = X + m * np;
        double *__restrict y = Y + m * np;
        for (int k = 0; k < np; k++) y[k] += f[k] * x[k];
        for (int q = 0; q < 3; q++) {
            double s = dot(y, phi + (q + 1) * stride + m * np, np);
            if (gga) for (int d = 0; d < 3; d++) {
                const double *__restrict a = phi + (4 + PAIR[q][d]) * stride + m * np, *__restrict g = f + (d + 1) * np;
                for (int k = 0; k < np; k++) s += x[k] * g[k] * a[k];
            }
            out[3 * m + q] -= 2 * s;
        }
    }
}

// ---------------------------------------------------------------- response and second derivatives

// Change of the density of one spin when its orbitals psi change by psi1, both with
// their gradients if gga
static void densityChange(int np, int no, int gga, const double *psi, const double *psi1, double *drho) {
    int stride = no * np;
    memset(drho, 0, sizeof(double) * np * (gga ? 4 : 1));
    for (int i = 0; i < no; i++) {
        const double *__restrict a = psi + i * np, *__restrict b = psi1 + i * np;
        for (int k = 0; k < np; k++) drho[k] += 2 * a[k] * b[k];
        if (gga) for (int d = 1; d < 4; d++) {
            const double *__restrict ad = a + d * stride, *__restrict bd = b + d * stride;
            double *__restrict r = drho + d * np;
            for (int k = 0; k < np; k++) r[k] += 2 * (ad[k] * b[k] + a[k] * bd[k]);
        }
    }
}

// What the potential f makes of orbitals psi and functions phi: V O = phi Zt + G psit with
// Z = f0 psi + f . grad psi (no x np) and, for gga, G = f . grad phi (nf x np)
template <class T> static void weigh(int nf, int np, int no, int gga, const double *f, const T *phi, const T *psi, T *Z, T *G) {
    for (int i = 0; i < no; i++) {
        T *__restrict z = Z + i * np;
        for (int k = 0; k < np; k++) z[k] = (T)f[k] * psi[i * np + k];
        if (gga) alongGradient(np, f, psi + i * np, no * np, z);
    }
    if (!gga) return;
    memset(G, 0, sizeof(T) * nf * np);
    for (int m = 0; m < nf; m++) alongGradient(np, f, phi + m * np, nf * np, G + m * np);
}

// Second derivatives by the same atom for functions r0 to r1 of a block, which are
// all on it: hess (3 x 3) += 2 sum_mu,g [f0 d2phi X + f_k (d3phi X + d2phi X_k)] with
// X = D phi and its gradient (nf x np each)
static void samePotentialHessian(int nf, int np, int r0, int r1, const double *phi, int gga, const double *f, const double *X, double *hess) {
    int stride = nf * np;
    for (int e = 0; e < 6; e++) {
        double s = 0;
        for (int m = r0; m < r1; m++) {
            const double *x = X + m * np, *p2 = phi + (4 + e) * stride + m * np;
            for (int k = 0; k < np; k++) s += f[k] * p2[k] * x[k];
            if (gga) for (int d = 0; d < 3; d++) {
                const double *p3 = phi + (10 + BY_PAIR[d][e]) * stride + m * np, *xd = x + (d + 1) * stride, *g = f + (d + 1) * np;
                for (int k = 0; k < np; k++) s += g[k] * (p3[k] * x[k] + p2[k] * xd[k]);
            }
        }
        hess[3 * AXES[e][0] + AXES[e][1]] += 2 * s;
        if (AXES[e][0] != AXES[e][1]) hess[3 * AXES[e][1] + AXES[e][0]] += 2 * s;
    }
}

static void functionalResponse(int np, int gga, int spins, int triplet, const double *rho, const double *second, const double *drho, double *df);

// V1 O for the changes of the potential of one spin, df (some x step numbers), all in
// one product: v (nf x some x no) in single precision
static void applyChanges(int some, int step, int nf, int np, int no, int gga, const float *Phi, const float *Psi, const double *df, float *v) {
    Scope scope;
    int all = some * no, stride = nf * np;
    float *Z = temp<float>((double)all * np), *G = temp<float>(gga ? stride : 1);
    for (int y = 0; y < some; y++) {
        weigh(nf, np, no, gga, df + y * step, Phi, Psi, Z + y * no * np, G);
        if (gga) multiply<float>(nf, np, no, 1, G, np, 1, Psi, 1, np, v + y * no, all);
    }
    multiply<float>(nf, np, all, 1, Phi, np, 1, Z, 1, np, v, all);
}

static float *rounded(const double *from, int size) {
    float *to = temp<float>(size);
    for (int i = 0; i < size; i++) to[i] = (float)from[i];
    return to;
}

static const int TOGETHER = 8;                                  // changes in one matrix product

// out[s] (count x n x no) += V1 O, where V1 is the change of the potential for changes
// C1[s] of the orbitals of each spin, from the nf functions index at a block of
// points. rho and second as in functionalResponse. In single precision, and with
// as few matrix products as possible: psi1 = C1t phi and Z = C1 psi give
//     drho = 2 psi psi1 and grad drho = 2 (grad psi psi1 + grad phi Z).
API(void, gridResponse)(int count, int spins, int triplet, int n, int nf, const int *index, int np, int gga, const double *phi,
                        const double *rho, const double *second, const int *nos, const double *const *psi, const double *const *C1, double *const *out) {
    Scope scope;
    int nq = gga ? 4 : 1, stride = nf * np;
    const float *Phi = rounded(phi, nq * stride), *Psi[2];
    for (int s = 0; s < spins; s++) Psi[s] = rounded(psi[s], nq * nos[s] * np);
    for (int y0 = 0; y0 < count; y0 += TOGETHER) {
        Scope scope;
        int some = least(count - y0, TOGETHER);
        double *drho = zeroed<double>(some * spins * nq * np), *df = temp<double>(some * spins * nq * np);
        for (int s = 0; s < spins; s++) {
            int no = nos[s], all = some * no;
            if (!no) continue;
            Scope scope;
            float *c = temp<float>(nf * all), *psi1 = zeroed<float>(all * np), *Z = temp<float>(stride), *sum = temp<float>(nq * np);
            for (int r = 0; r < nf; r++) for (int y = 0; y < some; y++) for (int i = 0; i < no; i++)
                c[r * all + y * no + i] = (float)C1[s][((y0 + y) * n + index[r]) * no + i];
            multiply<float>(all, nf, np, 1, c, 1, all, Phi, np, 1, psi1, np);
            for (int y = 0; y < some; y++) {
                memset(sum, 0, sizeof(float) * nq * np);
                auto collect = [&](int d, const float *__restrict a, const float *__restrict b) {
                    float *__restrict r = sum + d * np;
                    for (int k = 0; k < np; k++) r[k] += a[k] * b[k];
                };
                for (int d = 0; d < nq; d++) for (int i = 0; i < no; i++) collect(d, Psi[s] + (d * no + i) * np, psi1 + (y * no + i) * np);
                if (gga) {
                    memset(Z, 0, sizeof(float) * stride);
                    multiply<float>(nf, no, np, 1, c + y * no, all, 1, Psi[s], np, 1, Z, np);
                    for (int d = 1; d < 4; d++) for (int m = 0; m < nf; m++) collect(d, Phi + (d * nf + m) * np, Z + m * np);
                }
                double *to = drho + (y * spins + s) * nq * np;
                for (int k = 0; k < nq * np; k++) to[k] = 2 * (double)sum[k];
            }
        }
        for (int y = 0; y < some; y++) functionalResponse(np, gga, spins, triplet, rho, second, drho + y * spins * nq * np, df + y * spins * nq * np);
        for (int s = 0; s < spins; s++) {
            int no = nos[s], all = some * no;
            if (!no) continue;
            Scope scope;
            float *v = zeroed<float>(nf * all);
            applyChanges(some, spins * nq * np, nf, np, no, gga, Phi, Psi[s], df + s * nq * np, v);
            for (int r = 0; r < nf; r++) for (int y = 0; y < some; y++) for (int i = 0; i < no; i++)
                out[s][((y0 + y) * n + index[r]) * no + i] += v[r * all + y * no + i];
        }
    }
}

// Exchange-correlation part of the second derivatives by the positions of the atoms, from
// a block of points. Moving an atom changes its functions by minus their derivative along
// q. The functions of atom a (0 <= a < na) are rows from[a] to from[a + 1], and phi has
// derivatives two orders higher than the density. Adds to h (3 na x 3 na), and to F[s]
// (3 na x nf x no) the changes of the potential matrices times the orbitals O[s].
API(void, potentialHessian)(int na, const int *from, int nf, int np, int gga, int spins, const double *phi, const int *nos, const double *const *O,
                            const double *rho, const double *f, const double *second, double *h, double *const *F) {
    Scope scope;
    int nx = 3 * na, nq = gga ? 4 : 1, stride = nf * np, size = nq * np, both = spins == 1 ? 2 : 1;
    // Derivative along q of quantity d of the functions
    auto moved = [&](int q, int d) { return phi + (d ? 4 + PAIR[q][d - 1] : 1 + q) * stride; };
    double *drho = temp<double>((double)nx * spins * size), *df = temp<double>((double)nx * spins * size);
    const double *psi[2];
    for (int s = 0; s < spins; s++) {
        int no = nos[s], length = no * np;
        double *p = zeroed<double>((double)nq * length);
        for (int d = 0; d < nq; d++) orbitalsAt(nf, np, no, O[s], phi + d * stride, p + d * length);
        psi[s] = p;
        // Changes of the orbitals; the density with both derivatives on orbitals is
        // 2 psi1 psi1, for which first = psi1 and zeta = (f0 / 2 + f . grad) psi1
        Scope inner;
        double *psi1 = temp<double>((double)nq * length);
        double *first = temp<double>((double)nx * length), *zeta = temp<double>((double)nx * length);
        for (int a = 0, x = 0; a < na; a++) for (int q = 0; q < 3; q++, x++) {
            memset(psi1, 0, sizeof(double) * nq * length);
            for (int d = 0; d < nq; d++)
                multiply<double>(no, from[a + 1] - from[a], np, -1, O[s] + from[a] * no, 1, no, moved(q, d) + from[a] * np, np, 1, psi1 + d * length, np);
            densityChange(np, no, gga, psi[s], psi1, drho + (x * spins + s) * size);
            for (int i = 0; i < no; i++) {
                const double *u = psi1 + i * np, *v = f + s * size;
                double *z = zeta + x * length + i * np, *w = first + x * length + i * np;
                for (int k = 0; k < np; k++) { w[k] = u[k]; z[k] = 0.5 * v[k] * u[k]; }
                if (gga) alongGradient(np, v, u, length, z);
            }
        }
        double *H = zeroed<double>(nx * nx);
        multiply<double>(nx, length, nx, 2 * both, zeta, length, 1, first, 1, length, H, nx);
        for (int x = 0; x < nx; x++) for (int y = 0; y < nx; y++) h[x * nx + y] += H[x * nx + y] + H[y * nx + x];
    }
    for (int x = 0; x < nx; x++) functionalResponse(np, gga, spins, 0, rho, second, drho + x * spins * size, df + x * spins * size);
    multiply<double>(nx, spins * size, nx, both, drho, spins * size, 1, df, 1, spins * size, h, nx);
    const float *Phi = rounded(phi, nq * stride);
    for (int s = 0; s < spins; s++) {
        int no = nos[s];
        if (!no) continue;
        Scope inner;
        const double *fs = f + s * size;
        // Both derivatives on the same function
        double *X = zeroed<double>((double)nq * stride);
        for (int d = 0; d < nq; d++) multiply<double>(nf, no, np, 1, O[s], no, 1, psi[s] + d * no * np, np, 1, X + d * stride, np);
        for (int a = 0; a < na; a++) {
            double own[9] = {0};
            samePotentialHessian(nf, np, from[a], from[a + 1], phi, gga, fs, X, own);
            for (int i = 0; i < 9; i++) h[(3 * a + i / 3) * nx + 3 * a + i % 3] += both * own[i];
        }
        // The change of the potential
        const float *Psi = rounded(psi[s], nq * no * np);
        for (int x0 = 0; x0 < nx; x0 += TOGETHER) {
            Scope batch;
            int some = least(nx - x0, TOGETHER), all = some * no;
            float *v = zeroed<float>((double)nf * all);
            applyChanges(some, spins * size, nf, np, no, gga, Phi, Psi, df + (x0 * spins + s) * size, v);
            for (int r = 0; r < nf; r++) for (int y = 0; y < some; y++) for (int i = 0; i < no; i++)
                F[s][((x0 + y) * nf + r) * no + i] += v[r * all + y * no + i];
        }
        // The change of the functions: M_mu,nu is the element of the potential between phi_mu
        // and the derivative of phi_nu
        double *W = temp<double>(stride), *G = gga ? zeroed<double>(stride) : 0, *M = temp<double>((double)nf * nf);
        if (gga) for (int m = 0; m < nf; m++) alongGradient(np, fs, phi + m * np, stride, G + m * np);
        for (int q = 0; q < 3; q++) {
            for (int m = 0; m < nf; m++) {
                const double *u = moved(q, 0) + m * np;
                double *w = W + m * np;
                for (int k = 0; k < np; k++) w[k] = fs[k] * u[k];
                if (gga) for (int d = 1; d < 4; d++) {
                    const double *v = moved(q, d) + m * np, *g = fs + d * np;
                    for (int k = 0; k < np; k++) w[k] += g[k] * v[k];
                }
            }
            memset(M, 0, sizeof(double) * nf * nf);
            multiply<double>(nf, np, nf, 1, phi, np, 1, W, 1, np, M, nf);
            if (gga) multiply<double>(nf, np, nf, 1, G, np, 1, moved(q, 0), 1, np, M, nf);
            for (int a = 0; a < na; a++) {
                int r0 = from[a], rows = from[a + 1] - r0;
                double *out = F[s] + (3 * a + q) * nf * no;
                multiply<double>(nf, rows, no, -1, M + r0, nf, 1, O[s] + r0 * no, no, 1, out, no);
                multiply<double>(rows, nf, no, -1, M + r0, 1, nf, O[s], no, 1, out + r0 * no, no);
            }
        }
    }
}

// ---------------------------------------------------------------- weights

// Multiply weights w of n points, each belonging to an atom, by Becke's partition
// function. adjust and inverse distance: atoms x atoms.
API(void, becke)(int n, const double *x, const double *y, const double *z, const int *owner, double *w,
                 const double *adjust, const double *invR) {
    Scope scope;
    double *d = temp<double>(natom), *P = temp<double>(natom);
    for (int k = 0; k < n; k++) {
        for (int i = 0; i < natom; i++) {
            double a = x[k] - xyz[4 * i], b = y[k] - xyz[4 * i + 1], c = z[k] - xyz[4 * i + 2];
            d[i] = sqrt(a * a + b * b + c * c);
            P[i] = 1;
        }
        for (int i = 0; i < natom; i++) for (int j = 0; j < i; j++) {
            double m = (d[i] - d[j]) * invR[i * natom + j];
            m += adjust[i * natom + j] * (1 - m * m);
            for (int t = 0; t < 3; t++) m = 0.5 * m * (3 - m * m);
            P[i] *= 0.5 * (1 - m);
            P[j] *= 0.5 * (1 + m);
        }
        double s = 0;
        for (int i = 0; i < natom; i++) s += P[i];
        w[k] *= P[owner[k]] / s;
    }
}
