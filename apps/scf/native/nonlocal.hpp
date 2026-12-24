// The nonlocal correlation of Vydrov and Van Voorhis (VV10, J. Chem. Phys. 133, 244103),
// which describes dispersion through the density at pairs of points:
//
//     E = sum_i a_i (beta + 1/2 sum_j a_j F(g_ij, g_ji)),   F(g, h) = -3/2 / (g h (g + h)),
//     g_ij = omega_i R_ij^2 + kappa_i,   omega^2 = C (s / rho^2)^2 + 4 pi rho / 3,
//     kappa = 3/2 pi b (rho / (9 pi))^(1/6),   a = w rho,   s = |grad rho|^2,
//
// for the total density and grid points with weights w. The points that count are numbered
// over all engines, and slot has the number among those of an engine for each point of a
// block, or -1. Below, F1 is the derivative of F by its first argument, and so on.

static const double FAINT = 1e-8;                   // density that does not count

// What depends on the density at one point: omega and kappa with their derivatives
struct AtPoint {
    double omega, kappa, omegaR, omegaS, kappaR, omegaRR, omegaRS, omegaSS, kappaRR;
    AtPoint(double b, double C, double r, double s) {
        double r2 = r * r, r4 = r2 * r2, p = C * s * s / r4;
        omega = sqrt(p + 4 * PI / 3 * r);
        double half = 0.5 / omega;
        omegaR = half * (4 * PI / 3 - 4 * p / r);
        omegaS = half * 2 * C * s / r4;
        omegaRR = half * 20 * p / r2 - omegaR * omegaR / omega;
        omegaRS = -half * 8 * C * s / (r4 * r) - omegaR * omegaS / omega;
        omegaSS = half * 2 * C / r4 - omegaS * omegaS / omega;
        kappa = 1.5 * PI * b * pow(r / (9 * PI), 1.0 / 6);
        kappaR = kappa / (6 * r);
        kappaRR = -5 * kappaR / (6 * r);
    }
};
static inline double squared(const double *rho, int np, int k) {
    return pow2(rho[np + k]) + pow2(rho[2 * np + k]) + pow2(rho[3 * np + k]);
}

// The numbers of points of a block with density and gradient rho (4 x np) that count, from
// first on. Returns how many, and x, y, z, omega, kappa and a of each in the rows of out.
API(int, nonlocalPoints)(int np, const double *x, const double *y, const double *z, double b, double C, const double *w, const double *rho, int first, int *slot, float *out) {
    int n = 0;
    for (int k = 0; k < np; k++) {
        slot[k] = -1;
        if (rho[k] < FAINT) continue;
        AtPoint p(b, C, rho[k], squared(rho, np, k));
        slot[k] = first + n;
        float *to = out + 6 * n++;
        to[0] = (float)x[k]; to[1] = (float)y[k]; to[2] = (float)z[k];
        to[3] = (float)p.omega; to[4] = (float)p.kappa; to[5] = (float)(w[k] * rho[k]);
    }
    return n;
}

// For points i0 to i1 of all N, which are the columns of all (x, y, z, omega, kappa and a,
// with N a multiple of 4), the sums over j of a_j times F, F1 and F1 R^2 and, with second,
// F11, F11 R^2 and F11 R^4: the rows of out
API(void, nonlocalSums)(int i0, int i1, int N, const float *all, int second, double *out) {
    typedef Lanes<float> S;
    const float *x = all, *y = x + N, *z = y + N, *omega = z + N, *kappa = omega + N, *a = kappa + N;
    const int count = second ? 6 : 3, CHUNK = 512;
    for (int i = i0; i < i1; i++) {
        const V xi = S::splat(x[i]), yi = S::splat(y[i]), zi = S::splat(z[i]), oi = S::splat(omega[i]), ki = S::splat(kappa[i]);
        double total[6] = {0};
        for (int j0 = 0; j0 < N; j0 += CHUNK) {
            V sum[6];
            for (int c = 0; c < count; c++) sum[c] = S::splat(0);
            for (int j = j0; j < least(j0 + CHUNK, N); j += 4) {
                V dx = wasm_f32x4_sub(xi, load(x + j)), dy = wasm_f32x4_sub(yi, load(y + j)), dz = wasm_f32x4_sub(zi, load(z + j));
                V r2 = S::madd(dx, dx, S::madd(dy, dy, wasm_f32x4_mul(dz, dz)));
                V g = S::madd(oi, r2, ki), h = S::madd(load(omega + j), r2, load(kappa + j)), gh = wasm_f32x4_add(g, h);
                V inverse = wasm_f32x4_div(S::splat(1), wasm_f32x4_mul(wasm_f32x4_mul(g, h), gh));
                V f = wasm_f32x4_mul(wasm_f32x4_mul(S::splat(1.5), load(a + j)), inverse);          // -a F
                V dg = wasm_f32x4_mul(h, wasm_f32x4_add(g, gh)), f1 = wasm_f32x4_mul(wasm_f32x4_mul(f, inverse), dg);
                sum[0] = wasm_f32x4_sub(sum[0], f);
                sum[1] = wasm_f32x4_add(sum[1], f1);
                sum[2] = S::madd(f1, r2, sum[2]);
                if (!second) continue;
                // F11 = 3 (h - dg^2 / (g h (g + h))) / (g h (g + h))^2
                V f11 = wasm_f32x4_mul(wasm_f32x4_mul(wasm_f32x4_mul(S::splat(2), f), inverse), wasm_f32x4_sub(h, wasm_f32x4_mul(wasm_f32x4_mul(dg, dg), inverse)));
                V f11r = wasm_f32x4_mul(f11, r2);
                sum[3] = wasm_f32x4_add(sum[3], f11);
                sum[4] = wasm_f32x4_add(sum[4], f11r);
                sum[5] = S::madd(f11r, r2, sum[5]);
            }
            for (int c = 0; c < count; c++) {
                alignas(16) float lanes[4];
                store(lanes, sum[c]);
                total[c] += (double)lanes[0] + lanes[1] + lanes[2] + lanes[3];
            }
        }
        for (int c = 0; c < count; c++) out[c * (i1 - i0) + i - i0] = total[c];
    }
}

// Weighted derivatives f (4 x np) of the energy by the density and its gradient, from the
// sums for the n points of an engine. Returns the energy.
API(double, nonlocalPotential)(int np, double b, double C, const double *w, const double *rho, int n, const int *slot, const double *sums, double *f) {
    const double beta = pow(3 / (b * b), 0.75) / 32;
    double energy = 0;
    for (int k = 0; k < np; k++) {
        for (int q = 0; q < 4; q++) f[q * np + k] = 0;
        f[k] = w[k] * beta;
        energy += w[k] * rho[k] * beta;
        if (slot[k] < 0) continue;
        const double *s = sums + slot[k];
        double r = rho[k];
        AtPoint p(b, C, r, squared(rho, np, k));
        energy += 0.5 * w[k] * r * s[0];
        f[k] += w[k] * (s[0] + r * (p.kappaR * s[n] + p.omegaR * s[2 * n]));
        for (int q = 1; q < 4; q++) f[q * np + k] = 2 * w[k] * r * p.omegaS * s[2 * n] * rho[q * np + k];
    }
    return energy;
}

// ---------------------------------------------------------------- response
//
// For count changes of the density and gradient of a block, drho (count x 4 x np), the
// changes of a, and of kappa and omega times a, of its points: 3 x n x count, for the n
// points of an engine
API(void, nonlocalChanges)(int np, double b, double C, const double *w, const double *rho, int n, const int *slot, int count, const double *drho, float *out) {
    for (int k = 0; k < np; k++) if (slot[k] >= 0) {
        AtPoint p(b, C, rho[k], squared(rho, np, k));
        double a = w[k] * rho[k];
        for (int y = 0; y < count; y++) {
            const double *d = drho + y * 4 * np + k;
            double ds = 0;
            for (int q = np; q < 4 * np; q += np) ds += 2 * rho[q + k] * d[q];
            float *to = out + slot[k] * count + y;
            to[0] = (float)(w[k] * *d);
            to[n * count] = (float)(a * p.kappaR * *d);
            to[2 * n * count] = (float)(a * (p.omegaR * *d + p.omegaS * ds));
        }
    }
}

// out (3 x i1 - i0 x count) += sum over j of the matrix
//     F         F2        F2 R^2
//     F1        F12       F12 R^2
//     F1 R^2    F12 R^2   F12 R^4
// times the changes of all points (3 x N x count)
API(void, nonlocalProducts)(int i0, int i1, int N, const float *all, int count, const float *changes, double *out) {
    const float *x = all, *y = x + N, *z = y + N, *omega = z + N, *kappa = omega + N;
    const int ROWS = 96, COLUMNS = 256;
    Scope scope;
    float *M = temp<float>(9 * ROWS * COLUMNS);
    int n = i1 - i0;
    for (int j0 = 0; j0 < N; j0 += COLUMNS) for (int r0 = 0; r0 < n; r0 += ROWS) {
        int nj = least(N - j0, COLUMNS), ni = least(n - r0, ROWS);
        for (int r = 0; r < ni; r++) {
            int i = i0 + r0 + r;
            float *m[9];
            for (int c = 0; c < 9; c++) m[c] = M + (c * ROWS + r) * COLUMNS;
            const float *__restrict xj = x + j0, *__restrict yj = y + j0, *__restrict zj = z + j0, *__restrict oj = omega + j0, *__restrict kj = kappa + j0;
            float *__restrict m0 = m[0], *__restrict m1 = m[1], *__restrict m2 = m[2], *__restrict m3 = m[3], *__restrict m4 = m[4], *__restrict m5 = m[5], *__restrict m6 = m[6], *__restrict m8 = m[8];
            const float xi = x[i], yi = y[i], zi = z[i], oi = omega[i], ki = kappa[i];
            for (int j = 0; j < nj; j++) {
                float dx = xi - xj[j], dy = yi - yj[j], dz = zi - zj[j], r2 = dx * dx + dy * dy + dz * dz;
                float g = oi * r2 + ki, h = oj[j] * r2 + kj[j], gh = g + h, inverse = 1 / (g * h * gh);
                float f = 1.5f * inverse, square = f * inverse, dg = h * (g + gh), dh = g * (h + gh);
                float f1 = square * dg, f2 = square * dh, f12 = 2 * square * (gh - dg * dh * inverse);
                m0[j] = -f; m1[j] = f2; m2[j] = f2 * r2;
                m3[j] = f1; m4[j] = f12; m5[j] = f12 * r2;
                m6[j] = f1 * r2; m8[j] = f12 * r2 * r2;
            }
        }
        for (int c = 0; c < 9; c++)
            multiply<float>(ni, nj, count, 1, M + (c == 7 ? 5 : c) * ROWS * COLUMNS, COLUMNS, 1, changes + ((c % 3) * N + j0) * count, count, 1,
                out + ((c / 3) * n + r0) * count, count);
    }
}

// Changes df (count x 4 x np) of the f of nonlocalPotential, from the sums with second
// derivatives and the products for the n points of an engine
API(void, nonlocalResponse)(int np, double b, double C, const double *w, const double *rho, int n, const int *slot, const double *sums,
                            int count, const double *drho, const double *products, double *df) {
    memset(df, 0, sizeof(double) * count * 4 * np);
    for (int k = 0; k < np; k++) if (slot[k] >= 0) {
        const double *s = sums + slot[k];
        double r = rho[k], U = s[n], O = s[2 * n];
        AtPoint p(b, C, r, squared(rho, np, k));
        for (int y = 0; y < count; y++) {
            const double *d = drho + y * 4 * np + k, *t = products + slot[k] * count + y;
            double dr = *d, ds = 0, *f = df + y * 4 * np + k;
            for (int q = np; q < 4 * np; q += np) ds += 2 * rho[q + k] * d[q];
            double dKappa = p.kappaR * dr, dOmega = p.omegaR * dr + p.omegaS * ds;
            // Changes of the sums, and of rho times the ones with derivatives of F
            double dA = t[0] + U * dKappa + O * dOmega;
            double dU = dr * U + r * (t[n * count] + s[3 * n] * dKappa + s[4 * n] * dOmega);
            double dO = dr * O + r * (t[2 * n * count] + s[4 * n] * dKappa + s[5 * n] * dOmega);
            double byS = r * O * p.omegaS, dByS = dO * p.omegaS + r * O * (p.omegaRS * dr + p.omegaSS * ds);
            *f = w[k] * (dA + dU * p.kappaR + r * U * p.kappaRR * dr + dO * p.omegaR + r * O * (p.omegaRR * dr + p.omegaRS * ds));
            for (int q = np; q < 4 * np; q += np) f[q] = 2 * w[k] * (dByS * rho[q + k] + byS * d[q]);
        }
    }
}
