// Basis functions, densities and potentials at the points of a block of the grid. phi
// holds nf functions x np points for each quantity: values, x, y, z derivatives, the
// six second derivatives (AXES), and the ten third ones. Densities rho and potentials f
// have nq x np numbers for each spin: for the density, its gradient (if nq > 1) and, if nq
// is 5, the kinetic energy density tau = 1/2 sum_i |grad psi_i|^2. Orbitals are O (nf x no), with
// values psi (no x np for each quantity) and their gradients.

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
        // Leave out primitives that vanish at all points: the exponents decrease
        double *ep = temp<double>((double)G.np * n), nearest = r2[0];
        for (int i = 1; i < n; i++) nearest = r2[i] < nearest ? r2[i] : nearest;
        int steep = 0;
        while (steep < G.np && ex[steep] * nearest > 50) steep++;
        for (int k = steep; k < G.np; k++) decay(n, ex[k], r2, ep + k * n);
        for (int c = 0; c < G.nc; c++) {
            // Radial part, and (1/r) d/dr of it up to three times
            for (int o = 0; o <= order; o++) memset(g[o], 0, sizeof(double) * n);
            for (int k = steep; k < G.np; k++) {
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

// The terms c x^i y^j z^k of the m-th angular part for l, as c, i, j, k, ... (at most 28), for the graphics
// processor (core/gpu-grid.js). Returns their number.
API(int, angularTerms)(int l, int m, double *out) {
    const Solid &S = solid[l][m];
    for (int t = 0; t < S.n; t++, out += 4) { out[0] = S.c[t]; for (int k = 0; k < 3; k++) out[k + 1] = S.p[t][k]; }
    return S.n;
}

// ---------------------------------------------------------------- energy and gradient

// psi += the orbitals from the functions, for one quantity
static void orbitalsAt(int nf, int np, int no, const double *O, const double *phi, double *psi) {
    multiply<double>(no, nf, np, 1, O, 1, no, phi, np, 1, psi, np);
}

// Density of one spin
API(void, density)(int nf, int np, int no, const double *O, const double *phi, int nq, double *__restrict rho) {
    memset(rho, 0, sizeof(double) * np * nq);
    if (!no) return;
    Scope scope;
    int stride = nf * np;
    double *psi = zeroed<double>((double)no * np);
    orbitalsAt(nf, np, no, O, phi, psi);
    for (int i = 0; i < no; i++) for (int k = 0; k < np; k++) rho[k] += psi[i * np + k] * psi[i * np + k];
    if (nq == 1) return;
    if (nq > 4) {
        double *__restrict along = temp<double>((double)no * np), *__restrict tau = rho + 4 * np;
        for (int d = 1; d < 4; d++) {
            double *__restrict r = rho + d * np;
            memset(along, 0, sizeof(double) * no * np);
            orbitalsAt(nf, np, no, O, phi + d * stride, along);
            for (int i = 0; i < no * np; i += np) for (int k = 0; k < np; k++) {
                r[k] += 2 * psi[i + k] * along[i + k];
                tau[k] += 0.5 * along[i + k] * along[i + k];
            }
        }
        return;
    }
    double *Y = zeroed<double>(stride);                         // D phi
    multiply<double>(nf, no, np, 1, O, no, 1, psi, np, 1, Y, np);
    for (int d = 1; d < 4; d++) for (int m = 0; m < nf; m++) {
        const double *__restrict a = Y + m * np, *__restrict b = phi + d * stride + m * np;
        double *__restrict r = rho + d * np;
        for (int k = 0; k < np; k++) r[k] += 2 * a[k] * b[k];
    }
}

// v += sum_d f_d dphi/dd for one function
template <class T> static inline void alongGradient(int np, const double *f, const T *phi, int stride, T *__restrict v) {
    const T *__restrict x = phi + stride, *__restrict y = x + stride, *__restrict z = y + stride;
    const double *__restrict fx = f + np, *__restrict fy = fx + np, *__restrict fz = fy + np;
    for (int k = 0; k < np; k++) v[k] += (T)fx[k] * x[k] + (T)fy[k] * y[k] + (T)fz[k] * z[k];
}

// v = c f x for each of the rows of x
template <class T> static inline void timesPotential(int rows, int np, double c, const double *__restrict f, const T *x, T *v) {
    for (int m = 0; m < rows; m++) {
        const T *__restrict a = x + m * np;
        T *__restrict b = v + m * np;
        for (int k = 0; k < np; k++) b[k] = (T)(c * f[k]) * a[k];
    }
}

// V += half of the potential matrix, to be added to its transpose
API(void, potentialMatrix)(int single, int nf, int np, const double *phi, int nq, const double *f, double *V) {
    Scope scope;
    int stride = nf * np;
    double *Z = temp<double>(stride);
    auto add = [&](const double *right) {
        if (single) multiply<float>(nf, np, nf, 1, Z, np, 1, right, 1, np, V, nf);
        else multiply<double>(nf, np, nf, 1, Z, np, 1, right, 1, np, V, nf);
    };
    timesPotential(nf, np, 0.5, f, phi, Z);
    for (int m = 0; m < stride; m += np) alongGradient(np, f, phi + m, stride, Z + m);
    add(phi);
    if (nq > 4) for (int d = 1; d < 4; d++) {
        timesPotential(nf, np, 0.25, f + 4 * np, phi + d * stride, Z);
        add(phi + d * stride);
    }
}

// Derivative of the exchange-correlation energy with respect to moving each function:
// out (nf x 3), for phi with derivatives one order higher
API(void, potentialGradient)(int nf, int np, int no, const double *O, const double *phi, int nq, const double *f, double *out) {
    if (!no) return;
    Scope scope;
    int stride = nf * np;
    // X = D phi, Y = D (f . grad phi), and for tau T_d = 1/2 D f dphi/dd
    double *Z = zeroed<double>(stride), *psi = temp<double>((double)no * np), *X = zeroed<double>(stride), *Y = zeroed<double>(stride);
    double *T = nq > 4 ? zeroed<double>(3.0 * stride) : 0;
    auto timesDensity = [&](const double *from, double *to) {
        memset(psi, 0, sizeof(double) * no * np);
        orbitalsAt(nf, np, no, O, from, psi);
        multiply<double>(nf, no, np, 1, O, no, 1, psi, np, 1, to, np);
    };
    timesDensity(phi, X);
    for (int m = 0; m < stride; m += np) alongGradient(np, f, phi + m, stride, Z + m);
    timesDensity(Z, Y);
    if (T) for (int d = 0; d < 3; d++) {
        timesPotential(nf, np, 0.5, f + 4 * np, phi + (d + 1) * stride, Z);
        timesDensity(Z, T + d * stride);
    }
    for (int m = 0; m < nf; m++) {
        const double *__restrict x = X + m * np;
        double *__restrict y = Y + m * np;
        for (int k = 0; k < np; k++) y[k] += f[k] * x[k];
        for (int q = 0; q < 3; q++) {
            double s = dot(y, phi + (q + 1) * stride + m * np, np);
            for (int d = 0; d < 3; d++) {
                const double *__restrict a = phi + (4 + PAIR[q][d]) * stride + m * np, *__restrict g = f + (d + 1) * np;
                for (int k = 0; k < np; k++) s += x[k] * g[k] * a[k];
                if (T) s += dot(T + d * stride + m * np, a, np);
            }
            out[3 * m + q] -= 2 * s;
        }
    }
}

// ---------------------------------------------------------------- response and second derivatives

// Change of the density of one spin when its orbitals psi change by psi1, both with
// their gradients
static void densityChange(int np, int no, int nq, const double *psi, const double *psi1, double *drho) {
    int stride = no * np;
    memset(drho, 0, sizeof(double) * np * nq);
    for (int i = 0; i < no; i++) {
        const double *__restrict a = psi + i * np, *__restrict b = psi1 + i * np;
        double *__restrict tau = drho + 4 * np;
        for (int k = 0; k < np; k++) drho[k] += 2 * a[k] * b[k];
        for (int d = 1; d < 4; d++) {
            const double *__restrict ad = a + d * stride, *__restrict bd = b + d * stride;
            double *__restrict r = drho + d * np;
            for (int k = 0; k < np; k++) r[k] += 2 * (ad[k] * b[k] + a[k] * bd[k]);
            if (nq > 4) for (int k = 0; k < np; k++) tau[k] += ad[k] * bd[k];
        }
    }
}

// Second derivatives by the same atom for functions r0 to r1 of a block, which are
// all on it: hess (3 x 3) += 2 sum_mu,g [f0 d2phi X + f_k (d3phi X + d2phi X_k) + 1/2 f4
// d3phi X_k] with X = D phi and its gradient (nf x np each)
static void samePotentialHessian(int nf, int np, int r0, int r1, const double *phi, int nq, const double *f, const double *X, double *hess) {
    int stride = nf * np;
    for (int e = 0; e < 6; e++) {
        double s = 0;
        for (int m = r0; m < r1; m++) {
            const double *x = X + m * np, *p2 = phi + (4 + e) * stride + m * np, *t = f + 4 * np;
            for (int k = 0; k < np; k++) s += f[k] * p2[k] * x[k];
            for (int d = 0; d < 3; d++) {
                const double *p3 = phi + (10 + BY_PAIR[d][e]) * stride + m * np, *xd = x + (d + 1) * stride, *g = f + (d + 1) * np;
                for (int k = 0; k < np; k++) s += g[k] * (p3[k] * x[k] + p2[k] * xd[k]);
                if (nq > 4) for (int k = 0; k < np; k++) s += 0.5 * t[k] * p3[k] * xd[k];
            }
        }
        hess[3 * AXES[e][0] + AXES[e][1]] += 2 * s;
        if (AXES[e][0] != AXES[e][1]) hess[3 * AXES[e][1] + AXES[e][0]] += 2 * s;
    }
}

static float *rounded(const double *from, int size) {
    float *to = temp<float>(size);
    for (int i = 0; i < size; i++) to[i] = (float)from[i];
    return to;
}

static const int TOGETHER = 8;                                  // changes in one matrix product

// What follows is in single precision, and with as few matrix products as possible.

// Changes drho (some x step numbers) of the density of one spin, when its orbitals with
// values Psi change by coefficients c (nf x some x no). With psi1 = ct phi and Z = c psi,
//     drho = 2 psi psi1 and grad drho = 2 (grad psi psi1 + grad phi Z),
// but for tau the gradients of psi1 are needed anyway: dtau = grad psi . grad psi1.
static void densityChanges(int some, int step, int nf, int np, int no, int nq, const float *c, const float *Phi, const float *Psi, double *drho) {
    Scope scope;
    int all = some * no, stride = nf * np, size = all * np;
    float *psi1 = zeroed<float>((double)size * (nq > 4 ? 4 : 1)), *Z = temp<float>(stride), *sum = temp<float>(nq * np);
    for (int d = 0; d < (nq > 4 ? 4 : 1); d++) multiply<float>(all, nf, np, 1, c, 1, all, Phi + d * stride, np, 1, psi1 + d * size, np);
    for (int y = 0; y < some; y++) {
        memset(sum, 0, sizeof(float) * nq * np);
        auto collect = [&](int d, const float *__restrict a, const float *__restrict b) {
            float *__restrict r = sum + d * np;
            for (int k = 0; k < np; k++) r[k] += a[k] * b[k];
        };
        for (int i = 0; i < no; i++) {
            const float *own = psi1 + (y * no + i) * np, *psi = Psi + i * np;
            for (int d = 0; d < 4; d++) collect(d, psi + d * no * np, own);
            if (nq > 4) for (int d = 1; d < 4; d++) {
                collect(d, psi, own + d * size);
                collect(4, psi + d * no * np, own + d * size);
            }
        }
        if (nq == 4) {
            memset(Z, 0, sizeof(float) * stride);
            multiply<float>(nf, no, np, 1, c + y * no, all, 1, Psi, np, 1, Z, np);
            for (int d = 1; d < 4; d++) for (int m = 0; m < nf; m++) collect(d, Phi + (d * nf + m) * np, Z + m * np);
        }
        double *to = drho + y * step;
        for (int k = 0; k < nq * np; k++) to[k] = (k < 4 * np ? 2 : 1) * (double)sum[k];
    }
}

// The other way round, V1 O for changes df (some x step numbers) of the potential of one
// spin: v (nf x some x no) += phi Zt + G psit + sum_d dphi/dd (1/2 f4 dpsi/dd)t, where
// Z = f0 psi + f . grad psi and G = f . grad phi
static void applyChanges(int some, int step, int nf, int np, int no, int nq, const float *Phi, const float *Psi, const double *df, float *v) {
    Scope scope;
    int all = some * no, stride = nf * np, size = no * np;
    float *Z = temp<float>((double)all * np), *G = temp<float>(stride);
    for (int y = 0; y < some; y++) {
        const double *f = df + y * step;
        timesPotential(no, np, 1, f, Psi, Z + y * size);
        for (int i = 0; i < size; i += np) alongGradient(np, f, Psi + i, size, Z + y * size + i);
        memset(G, 0, sizeof(float) * stride);
        for (int m = 0; m < stride; m += np) alongGradient(np, f, Phi + m, stride, G + m);
        multiply<float>(nf, np, no, 1, G, np, 1, Psi, 1, np, v + y * no, all);
    }
    multiply<float>(nf, np, all, 1, Phi, np, 1, Z, 1, np, v, all);
    if (nq > 4) for (int d = 1; d < 4; d++) {
        for (int y = 0; y < some; y++) timesPotential(no, np, 0.5, df + y * step + 4 * np, Psi + d * size, Z + y * size);
        multiply<float>(nf, np, all, 1, Phi + d * stride, np, 1, Z, 1, np, v, all);
    }
}

// The two for the nf functions index of all n, and count changes together: from C1[s] (count
// x n x no) of the orbitals of each spin to drho (count x spins x nq x np), and from df to
// out[s] (as C1) += V1 O
API(void, changesOfDensity)(int count, int spins, int n, int nf, const int *index, int np, int nq, const double *phi,
                            const int *nos, const double *const *psi, const double *const *C1, double *drho) {
    memset(drho, 0, sizeof(double) * count * spins * nq * np);
    for (int s = 0; s < spins; s++) if (int no = nos[s]) {
        Scope scope;
        const float *Phi = rounded(phi, 4 * nf * np), *Psi = rounded(psi[s], 4 * no * np);
        float *c = temp<float>((double)nf * TOGETHER * no);
        for (int y0 = 0; y0 < count; y0 += TOGETHER) {
            int some = least(count - y0, TOGETHER), all = some * no;
            for (int r = 0; r < nf; r++) for (int y = 0; y < some; y++) for (int i = 0; i < no; i++)
                c[r * all + y * no + i] = (float)C1[s][((y0 + y) * n + index[r]) * no + i];
            densityChanges(some, spins * nq * np, nf, np, no, nq, c, Phi, Psi, drho + (y0 * spins + s) * nq * np);
        }
    }
}
API(void, changesOfPotential)(int count, int spins, int n, int nf, const int *index, int np, int nq, const double *phi,
                              const int *nos, const double *const *psi, const double *df, double *const *out) {
    for (int s = 0; s < spins; s++) if (int no = nos[s]) {
        Scope scope;
        const float *Phi = rounded(phi, 4 * nf * np), *Psi = rounded(psi[s], 4 * no * np);
        float *v = temp<float>((double)nf * TOGETHER * no);
        for (int y0 = 0; y0 < count; y0 += TOGETHER) {
            int some = least(count - y0, TOGETHER), all = some * no;
            memset(v, 0, sizeof(float) * nf * all);
            applyChanges(some, spins * nq * np, nf, np, no, nq, Phi, Psi, df + (y0 * spins + s) * nq * np, v);
            for (int r = 0; r < nf; r++) for (int y = 0; y < some; y++) for (int i = 0; i < no; i++)
                out[s][((y0 + y) * n + index[r]) * no + i] += v[r * all + y * no + i];
        }
    }
}

// Exchange-correlation part of the second derivatives by the positions of the atoms, from
// a block of points, except for what follows from the change of the potential. Moving an
// atom changes its functions by minus their derivative along q. The functions of atom a (0
// <= a < na) are rows from[a] to from[a + 1], and phi has derivatives two orders higher
// than the density. Adds to h (3 na x 3 na), and to F[s] (3 na x nf x no) the changes of the
// matrices of the potential f times the orbitals O[s]. Gives the changes of the density,
// drho (3 na x spins x nq x np), and the orbitals psi[s] with their gradients.
API(void, potentialHessian)(int na, const int *from, int nf, int np, int nq, int spins, const double *phi, const int *nos, const double *const *O,
                            const double *f, double *h, double *const *F, double *drho, double *const *psi) {
    int nx = 3 * na, stride = nf * np, size = nq * np, both = spins == 1 ? 2 : 1;
    // Derivative along q of quantity d of the functions
    auto moved = [&](int q, int d) { return phi + (d ? 4 + PAIR[q][d - 1] : 1 + q) * stride; };
    memset(drho, 0, sizeof(double) * nx * spins * size);
    for (int s = 0; s < spins; s++) {
        int no = nos[s], length = no * np, parts = nq > 4 ? 4 : 1;
        if (!no) continue;
        const double *fs = f + s * size, *ft = fs + 4 * np;
        memset(psi[s], 0, sizeof(double) * 4 * length);
        for (int d = 0; d < 4; d++) orbitalsAt(nf, np, no, O[s], phi + d * stride, psi[s] + d * length);
        {
            // Changes of the orbitals; the density with both derivatives on orbitals is
            // 2 psi1 psi1, for which first = psi1 and zeta = (f0 / 2 + f . grad) psi1, and
            // tau is grad psi1 . grad psi1
            Scope scope;
            double *psi1 = temp<double>(4.0 * length);
            double *first = temp<double>((double)nx * parts * length), *zeta = temp<double>((double)nx * parts * length);
            for (int a = 0, x = 0; a < na; a++) for (int q = 0; q < 3; q++, x++) {
                memset(psi1, 0, sizeof(double) * 4 * length);
                for (int d = 0; d < 4; d++)
                    multiply<double>(no, from[a + 1] - from[a], np, -1, O[s] + from[a] * no, 1, no, moved(q, d) + from[a] * np, np, 1, psi1 + d * length, np);
                densityChange(np, no, nq, psi[s], psi1, drho + (x * spins + s) * size);
                double *z = zeta + (size_t)x * parts * length;
                memcpy(first + (size_t)x * parts * length, psi1, sizeof(double) * parts * length);
                timesPotential(no, np, 0.5, fs, psi1, z);
                for (int i = 0; i < length; i += np) alongGradient(np, fs, psi1 + i, length, z + i);
                for (int d = 1; d < parts; d++) timesPotential(no, np, 0.25, ft, psi1 + d * length, z + d * length);
            }
            double *H = zeroed<double>(nx * nx);
            multiply<double>(nx, parts * length, nx, 2 * both, zeta, parts * length, 1, first, 1, parts * length, H, nx);
            for (int x = 0; x < nx; x++) for (int y = 0; y < nx; y++) h[x * nx + y] += H[x * nx + y] + H[y * nx + x];
        }
        Scope scope;
        // Both derivatives on the same function
        double *X = zeroed<double>(4.0 * stride);
        for (int d = 0; d < 4; d++) multiply<double>(nf, no, np, 1, O[s], no, 1, psi[s] + d * length, np, 1, X + d * stride, np);
        for (int a = 0; a < na; a++) {
            double own[9] = {0};
            samePotentialHessian(nf, np, from[a], from[a + 1], phi, nq, fs, X, own);
            for (int i = 0; i < 9; i++) h[(3 * a + i / 3) * nx + 3 * a + i % 3] += both * own[i];
        }
        // The change of the functions: M_mu,nu is the element of the potential between phi_mu
        // and the derivative of phi_nu
        double *Z = temp<double>(stride), *G = zeroed<double>(stride), *M = temp<double>((double)nf * nf);
        for (int m = 0; m < stride; m += np) alongGradient(np, fs, phi + m, stride, G + m);
        for (int q = 0; q < 3; q++) {
            memset(M, 0, sizeof(double) * nf * nf);
            timesPotential(nf, np, 1, fs, moved(q, 0), Z);
            for (int d = 1; d < 4; d++) {
                const double *v = moved(q, d), *g = fs + d * np;
                for (int m = 0; m < stride; m += np) for (int k = 0; k < np; k++) Z[m + k] += g[k] * v[m + k];
            }
            multiply<double>(nf, np, nf, 1, phi, np, 1, Z, 1, np, M, nf);
            multiply<double>(nf, np, nf, 1, G, np, 1, moved(q, 0), 1, np, M, nf);
            if (nq > 4) for (int d = 1; d < 4; d++) {
                timesPotential(nf, np, 0.5, ft, moved(q, d), Z);
                multiply<double>(nf, np, nf, 1, phi + d * stride, np, 1, Z, 1, np, M, nf);
            }
            for (int a = 0; a < na; a++) {
                int r0 = from[a], rows = from[a + 1] - r0;
                double *out = F[s] + (3 * a + q) * nf * no;
                multiply<double>(nf, rows, no, -1, M + r0, nf, 1, O[s] + r0 * no, no, 1, out, no);
                multiply<double>(rows, nf, no, -1, M + r0, 1, nf, O[s], no, 1, out + r0 * no, no);
            }
        }
    }
}

// ---------------------------------------------------------------- magnetic fields
//
// In a field B, tau is made of (p + A) psi with A = B x r / 2, so that it does not depend on
// the origin (Maximoff and Scuseria, Chem. Phys. Lett. 390, 408), and the basis functions
// have phases (see properties.hpp). at: x, y, z of the points, 3 x np; centers: nf x 3.

// N_mu,nu (3 x nf x nf) += sum_g f phi_mu (r - R_mu) x grad phi_nu
API(void, kineticMoments)(int nf, int np, const double *phi, const double *at, const double *centers, const double *f, double *N) {
    Scope scope;
    int stride = nf * np;
    double *Z = temp<double>(stride);
    for (int q = 0; q < 3; q++) {                               // component q of what goes with grad phi
        for (int m = 0; m < nf; m++) for (int k = 0; k < np; k++) Z[m * np + k] = f[k] * phi[m * np + k] * (at[q * np + k] - centers[3 * m + q]);
        int u = (q + 1) % 3, v = (q + 2) % 3;                   // (a x b)_u = a_v b_q - a_q b_v, (a x b)_v = a_q b_u - a_u b_q
        multiply<double>(nf, np, nf, -1, Z, np, 1, phi + (1 + v) * stride, 1, np, N + u * nf * nf, nf);
        multiply<double>(nf, np, nf, 1, Z, np, 1, phi + (1 + u) * stride, 1, np, N + v * nf * nf, nf);
    }
}

// The current J of the electrons by a field along each axis b, for a density D (nf x nf) that
// changes by i D1 (3 x nf x nf), weighed by f, gives a magnetic moment t at each of count
// points C the energy sum_g f (r_C x J)_t / r_C^3: out (count x 3 x 3) += that, for b and t.
//     J_b = sum D_mu,nu [((R_mu - R_nu) x r)_b phi_mu grad phi_nu + phi_mu phi_nu e_b x (r - R_nu)] / 2
//           + sum D1_nu,mu phi_mu grad phi_nu
API(void, currentMoments)(int nf, int np, const double *phi, const double *at, const double *centers, const double *D, const double *D1, const double *f,
                          int count, const double *points, double *out) {
    Scope scope;
    int stride = nf * np;
    double *J = zeroed<double>(9 * np), *X = zeroed<double>(stride), *Y = temp<double>(stride), *Z = temp<double>(stride);
    double *rho = zeroed<double>(4 * np), *S = zeroed<double>(9 * np);   // sum phi X with 1 and R_nu, and S_ad below
    multiply<double>(nf, nf, np, 1, D, nf, 1, phi, np, 1, X, np);
    for (int m = 0; m < nf; m++) for (int k = 0; k < np; k++) {
        double d = phi[m * np + k] * X[m * np + k];
        rho[k] += d;
        for (int a = 0; a < 3; a++) rho[(1 + a) * np + k] += centers[3 * m + a] * d;
    }
    // S_ad = sum D_mu,nu (R_mu - R_nu)_a phi_mu dphi_nu/dd
    for (int a = 0; a < 3; a++) {
        for (int m = 0; m < nf; m++) for (int k = 0; k < np; k++) {
            Z[m * np + k] = centers[3 * m + a] * phi[m * np + k];
            Y[m * np + k] = -centers[3 * m + a] * X[m * np + k];
        }
        multiply<double>(nf, nf, np, 1, D, nf, 1, Z, np, 1, Y, np);
        for (int d = 0; d < 3; d++) for (int m = 0; m < nf; m++) for (int k = 0; k < np; k++) S[(3 * a + d) * np + k] += Y[m * np + k] * phi[((1 + d) * nf + m) * np + k];
    }
    for (int b = 0; b < 3; b++) {
        int u = (b + 1) % 3, v = (b + 2) % 3;
        const double *x = at + u * np, *y = at + v * np;
        double *j = J + 3 * b * np;
        for (int d = 0; d < 3; d++) for (int k = 0; k < np; k++) j[d * np + k] += 0.5 * (S[(3 * u + d) * np + k] * y[k] - S[(3 * v + d) * np + k] * x[k]);
        // e_b x a = a_u e_v - a_v e_u
        for (int k = 0; k < np; k++) {
            j[v * np + k] += 0.5 * (x[k] * rho[k] - rho[(1 + u) * np + k]);
            j[u * np + k] -= 0.5 * (y[k] * rho[k] - rho[(1 + v) * np + k]);
        }
        memset(Y, 0, sizeof(double) * stride);
        multiply<double>(nf, nf, np, 1, D1 + b * nf * nf, nf, 1, phi, np, 1, Y, np);
        for (int d = 0; d < 3; d++) for (int m = 0; m < nf; m++) for (int k = 0; k < np; k++) j[d * np + k] += Y[m * np + k] * phi[((1 + d) * nf + m) * np + k];
    }
    for (int c = 0; c < count; c++) for (int k = 0; k < np; k++) {
        double r[3], r2 = 0;
        for (int a = 0; a < 3; a++) { r[a] = at[a * np + k] - points[3 * c + a]; r2 += r[a] * r[a]; }
        double w = r2 > 1e-20 ? f[k] / (r2 * sqrt(r2)) : 0;
        for (int b = 0; b < 3; b++) for (int t = 0; t < 3; t++) {
            int u = (t + 1) % 3, v = (t + 2) % 3;
            out[9 * c + 3 * b + t] += w * (r[u] * J[(3 * b + v) * np + k] - r[v] * J[(3 * b + u) * np + k]);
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
