// Dense matrices, stored by rows.

// ---------------------------------------------------------------- products

static const int MR = 4;                                // rows of A, and columns of B,
template <class R> constexpr int NR = 3 * Lanes<R>::N;  // in the innermost product
static const int KC = 256, MC = 128, NC = 1536;         // blocks that fit the caches

// out (MR x NR) = sum over k of a column of a times a row of b
template <class R> static inline void innermost(int k, const R *a, const R *b, R *out) {
    typedef Lanes<R> L;
    const int W = L::N;
    V c00 = L::splat(0), c01 = c00, c02 = c00, c10 = c00, c11 = c00, c12 = c00;
    V c20 = c00, c21 = c00, c22 = c00, c30 = c00, c31 = c00, c32 = c00;
    for (; k > 0; k--, a += MR, b += 3 * W) {
        V b0 = load(b), b1 = load(b + W), b2 = load(b + 2 * W), x = L::repeat(a);
        c00 = L::madd(x, b0, c00); c01 = L::madd(x, b1, c01); c02 = L::madd(x, b2, c02);
        x = L::repeat(a + 1);
        c10 = L::madd(x, b0, c10); c11 = L::madd(x, b1, c11); c12 = L::madd(x, b2, c12);
        x = L::repeat(a + 2);
        c20 = L::madd(x, b0, c20); c21 = L::madd(x, b1, c21); c22 = L::madd(x, b2, c22);
        x = L::repeat(a + 3);
        c30 = L::madd(x, b0, c30); c31 = L::madd(x, b1, c31); c32 = L::madd(x, b2, c32);
    }
    store(out, c00); store(out + W, c01); store(out + 2 * W, c02); out += 3 * W;
    store(out, c10); store(out + W, c11); store(out + 2 * W, c12); out += 3 * W;
    store(out, c20); store(out + W, c21); store(out + 2 * W, c22); out += 3 * W;
    store(out, c30); store(out + W, c31); store(out + 2 * W, c32);
}

// C += alpha out for the h x w corner of an innermost product
template <class R, class T> static inline void addTile(int h, int w, R alpha, const R *out, T *C, int ldc) {
    const int N = NR<R>;
    if (h == MR && w == N) {
        for (int x = 0; x < MR; x++) for (int y = 0; y < N; y++) C[x * ldc + y] += alpha * out[x * N + y];
    } else {
        for (int x = 0; x < h; x++) for (int y = 0; y < w; y++) C[x * ldc + y] += alpha * out[x * N + y];
    }
}

// Copy kc columns of n rows of A, W rows side by side, with zeros after the last
template <int W, class R, class T> static void pack(int n, int kc, const T *A, int rs, int cs, R *to) {
    for (int i = 0; i < n; i += W, A += W * rs, to += W * kc) {
        if (rs == 1 && n - i >= W) {
            for (int k = 0; k < kc; k++) for (int x = 0; x < W; x++) to[k * W + x] = A[k * cs + x];
        } else {
            for (int x = 0; x < W; x++) {
                const T *a = A + x * rs;
                if (i + x < n) for (int k = 0; k < kc; k++) to[k * W + x] = a[k * cs];
                else for (int k = 0; k < kc; k++) to[k * W + x] = 0;
            }
        }
    }
}

// C += alpha A B with the arithmetic of R, for A (n x m), B (m x p) and C (n x p). A
// and B have strides (rs, cs) between rows and between columns, so either may be
// transposed. With lower, only the part of C on and below the diagonal is wanted.
template <class R, class TA, class TB, class TC>
static void multiply(int n, int m, int p, double alpha, const TA *A, int rsa, int csa, const TB *B, int rsb, int csb,
                     TC *C, int ldc, bool lower = false) {
    const int N = NR<R>;
    Scope scope;
    int kcmax = least(m, KC);
    R *pb = temp<R>((double)kcmax * (least(p, NC) + N)), *pa = temp<R>((double)kcmax * (least(n, MC) + MR));
    alignas(16) R out[MR * N];
    for (int j0 = 0; j0 < p; j0 += NC) for (int k0 = 0; k0 < m; k0 += KC) {
        int nc = least(p - j0, NC), kc = least(m - k0, KC);
        pack<N>(nc, kc, B + k0 * rsb + j0 * csb, csb, rsb, pb);
        for (int i0 = 0; i0 < n; i0 += MC) {
            int mc = least(n - i0, MC);
            if (lower && i0 + mc <= j0) continue;
            pack<MR>(mc, kc, A + i0 * rsa + k0 * csa, rsa, csa, pa);
            for (int j = 0; j < nc; j += N) for (int i = 0; i < mc; i += MR) {
                if (lower && j0 + j >= i0 + i + MR) continue;
                innermost<R>(kc, pa + i * kc, pb + j * kc, out);
                addTile<R>(least(mc - i, MR), least(nc - j, N), (R)alpha, out, C + (i0 + i) * ldc + j0 + j, ldc);
            }
        }
    }
}

API(void, gemm)(int n, int m, int p, double alpha, const double *A, int rsa, int csa, const double *B, int rsb, int csb,
                double *C, int ldc) {
    multiply<double>(n, m, p, alpha, A, rsa, csa, B, rsb, csb, C, ldc);
}

// ---------------------------------------------------------------- vectors

static double dot(const double *__restrict a, const double *__restrict b, int n) {
    V s0 = D2::splat(0), s1 = s0, s2 = s0, s3 = s0;
    int k = 0;
    for (; k + 7 < n; k += 8) {
        s0 = D2::madd(load(a + k), load(b + k), s0);
        s1 = D2::madd(load(a + k + 2), load(b + k + 2), s1);
        s2 = D2::madd(load(a + k + 4), load(b + k + 4), s2);
        s3 = D2::madd(load(a + k + 6), load(b + k + 6), s3);
    }
    s0 = add(add(s0, s1), add(s2, s3));
    double s = low(s0) + high(s0);
    for (; k < n; k++) s += a[k] * b[k];
    return s;
}

static void axpy(double a, const double *__restrict x, double *__restrict y, int n) {
    V v = D2::splat(a);
    int k = 0;
    for (; k + 3 < n; k += 4) {
        store(y + k, D2::madd(v, load(x + k), load(y + k)));
        store(y + k + 2, D2::madd(v, load(x + k + 2), load(y + k + 2)));
    }
    for (; k < n; k++) y[k] += a * x[k];
}

// y += sum_j c[j] X[idx[j]] for the rows of X (width n, distance ld)
static void combine(int rows, const double *c, const int *idx, const double *X, int ld, double *__restrict y, int n) {
    int j = 0;
    for (; j + 3 < rows; j += 4) {
        const double *x0 = X + idx[j] * ld, *x1 = X + idx[j + 1] * ld, *x2 = X + idx[j + 2] * ld, *x3 = X + idx[j + 3] * ld;
        V c0 = D2::splat(c[j]), c1 = D2::splat(c[j + 1]), c2 = D2::splat(c[j + 2]), c3 = D2::splat(c[j + 3]);
        int k = 0;
        for (; k + 1 < n; k += 2) {
            V s = D2::madd(c0, load(x0 + k), load(y + k));
            s = D2::madd(c1, load(x1 + k), s);
            s = D2::madd(c2, load(x2 + k), s);
            store(y + k, D2::madd(c3, load(x3 + k), s));
        }
        for (; k < n; k++) y[k] += c[j] * x0[k] + c[j + 1] * x1[k] + c[j + 2] * x2[k] + c[j + 3] * x3[k];
    }
    for (; j < rows; j++) axpy(c[j], X + idx[j] * ld, y, n);
}

// y += A x and y += At x for A (n x m), row by row
API(void, gemv)(int n, int m, const double *A, const double *x, double *y) {
    for (int i = 0; i < n; i++) y[i] += dot(A + i * m, x, m);
}
API(void, gemvt)(int n, int m, const double *A, const double *x, double *y) {
    for (int i = 0; i < n; i++) if (x[i] != 0) axpy(x[i], A + i * m, y, m);
}

// ---------------------------------------------------------------- triangular matrices

static const int NB = 48;

// In-place Cholesky factor A = L Lt, upper part zeroed. Returns 0 if singular.
API(int, cholesky)(int n, double *A) {
    for (int j0 = 0; j0 < n; j0 += NB) {
        int j1 = least(j0 + NB, n);
        if (j0) multiply<double>(n - j0, j0, j1 - j0, -1, A + j0 * n, n, 1, A + j0 * n, 1, n, A + j0 * n + j0, n);
        for (int j = j0; j < j1; j++) {
            double *aj = A + j * n, d = aj[j] - dot(aj + j0, aj + j0, j - j0);
            if (!(d > 1e-14)) return 0;
            aj[j] = d = sqrt(d);
            for (int i = j + 1; i < n; i++) {
                double *ai = A + i * n;
                ai[j] = (ai[j] - dot(ai + j0, aj + j0, j - j0)) / d;
            }
        }
    }
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) A[i * n + j] = 0;
    return 1;
}

// Solve L y = b for every row b of X (r x n), in place
API(void, forward)(int r, int n, const double *L, double *X) {
    for (int r0 = 0; r0 < r; r0 += MC) {
        int nr = least(r - r0, MC);
        double *Y = X + r0 * n;
        for (int j0 = 0; j0 < n; j0 += NB) {
            int w = least(n - j0, NB);
            if (j0) multiply<double>(nr, j0, w, -1, Y, n, 1, L + j0 * n, 1, n, Y + j0, n);
            for (int i = 0; i < nr; i++) {
                double *y = Y + i * n + j0;
                for (int j = 0; j < w; j++) {
                    const double *l = L + (j0 + j) * n + j0;
                    y[j] = (y[j] - dot(l, y, j)) / l[j];
                }
            }
        }
    }
}

// Solve Lt x = b for every row b of X (r x n), in place
API(void, backward)(int r, int n, const double *L, double *X) {
    for (int r0 = 0; r0 < r; r0 += MC) {
        int nr = least(r - r0, MC);
        double *Y = X + r0 * n;
        for (int j0 = (n - 1) / NB * NB; j0 >= 0; j0 -= NB) {
            int w = least(n - j0, NB), j1 = j0 + w;
            if (j1 < n) multiply<double>(nr, n - j1, w, -1, Y + j1, n, 1, L + j1 * n + j0, n, 1, Y + j0, n);
            for (int i = 0; i < nr; i++) {
                double *y = Y + i * n + j0;
                for (int j = w - 1; j >= 0; j--) {
                    const double *l = L + (j0 + j) * n + j0;
                    y[j] /= l[j];
                    axpy(-y[j], l, y, j);
                }
            }
        }
    }
}

// ---------------------------------------------------------------- eigenvectors

// Eigenvalues d (ascending) and eigenvectors, as the rows of V, of the symmetric
// matrix V: Householder tridiagonalization, then implicit QL (EISPACK tred2 and
// tql2, after the public domain JAMA library), with V stored by columns so that
// inner loops run over contiguous memory
API(void, eigh)(int n, double *V, double *d) {
    Scope scope;
    double *e = temp<double>(n);
#define A(k, j) V[(j) * n + (k)]
    for (int j = 0; j < n; j++) d[j] = A(n - 1, j);
    for (int i = n - 1; i > 0; i--) {
        double scale = 0, h = 0;
        for (int k = 0; k < i; k++) scale += fabs(d[k]);
        if (scale == 0) {
            e[i] = d[i - 1];
            for (int j = 0; j < i; j++) { d[j] = A(i - 1, j); A(i, j) = 0; A(j, i) = 0; }
        } else {
            for (int k = 0; k < i; k++) { d[k] /= scale; h += d[k] * d[k]; }
            double f = d[i - 1], g = f > 0 ? -sqrt(h) : sqrt(h);
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            for (int j = 0; j < i; j++) e[j] = 0;
            for (int j = 0; j < i; j++) {
                double *vj = &A(0, j);
                A(j, i) = f = d[j];
                e[j] += vj[j] * f + dot(vj + j + 1, d + j + 1, i - j - 1);
                axpy(f, vj + j + 1, e + j + 1, i - j - 1);
            }
            f = 0;
            for (int j = 0; j < i; j++) { e[j] /= h; f += e[j] * d[j]; }
            axpy(-f / (h + h), d, e, i);
            for (int j = 0; j < i; j++) {
                double *vj = &A(0, j);
                f = d[j]; g = e[j];
                axpy(-f, e + j, vj + j, i - j);
                axpy(-g, d + j, vj + j, i - j);
                d[j] = vj[i - 1];
                vj[i] = 0;
            }
        }
        d[i] = h;
    }
    for (int i = 0; i < n - 1; i++) {
        A(n - 1, i) = A(i, i);
        A(i, i) = 1;
        double h = d[i + 1], *vi = &A(0, i + 1);
        if (h != 0) {
            for (int k = 0; k <= i; k++) d[k] = vi[k] / h;
            for (int j = 0; j <= i; j++) axpy(-dot(vi, &A(0, j), i + 1), d, &A(0, j), i + 1);
        }
        for (int k = 0; k <= i; k++) vi[k] = 0;
    }
    for (int j = 0; j < n; j++) { d[j] = A(n - 1, j); A(n - 1, j) = 0; }
    A(n - 1, n - 1) = 1;
    for (int i = 1; i < n; i++) e[i - 1] = e[i];
    e[n - 1] = 0;
    double f = 0, tst = 0;
    for (int l = 0; l < n; l++) {
        double t = fabs(d[l]) + fabs(e[l]);
        if (t > tst) tst = t;
        int m = l;
        while (m < n - 1 && fabs(e[m]) > 2.3e-16 * tst) m++;
        if (m > l) {
            do {
                double g = d[l], p = (d[l + 1] - g) / (2 * e[l]), r = sqrt(p * p + 1);
                if (p < 0) r = -r;
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                double dl1 = d[l + 1], h = g - d[l];
                for (int i = l + 2; i < n; i++) d[i] -= h;
                f += h;
                p = d[m];
                double c = 1, c2 = 1, c3 = 1, el1 = e[l + 1], s = 0, s2 = 0;
                for (int i = m - 1; i >= l; i--) {
                    c3 = c2; c2 = c; s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = sqrt(p * p + e[i] * e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    double *__restrict a = &A(0, i), *__restrict b = &A(0, i + 1);
                    v128_t vs = D2::splat(s), vc = D2::splat(c), vm = D2::splat(-s);
                    int k = 0;
                    for (; k + 1 < n; k += 2) {
                        v128_t wa = load(a + k), wb = load(b + k);
                        store(b + k, D2::madd(vs, wa, mul(vc, wb)));
                        store(a + k, D2::madd(vc, wa, mul(vm, wb)));
                    }
                    for (; k < n; k++) { double wa = a[k], wb = b[k]; b[k] = s * wa + c * wb; a[k] = c * wa - s * wb; }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
            } while (fabs(e[l]) > 2.3e-16 * tst);
        }
        d[l] += f;
        e[l] = 0;
    }
#undef A
    for (int i = 0; i < n - 1; i++) {       // selection sort, few swaps
        int k = i;
        for (int j = i + 1; j < n; j++) if (d[j] < d[k]) k = j;
        if (k == i) continue;
        double t = d[i]; d[i] = d[k]; d[k] = t;
        double *a = V + i * n, *b = V + k * n;
        for (int x = 0; x < n; x++) { t = a[x]; a[x] = b[x]; b[x] = t; }
    }
}

// Multiply every row of X (r x n) by the matrix whose rows are V (n x n), X <- X V, or by its
// transpose, in place
API(void, rotate)(int r, int n, const double *V, int transposed, double *X) {
    Scope scope;
    double *Y = temp<double>((double)least(r, MC) * n);
    for (int r0 = 0; r0 < r; r0 += MC) {
        int nr = least(r - r0, MC);
        memset(Y, 0, sizeof(double) * nr * n);
        multiply<double>(nr, n, n, 1, X + r0 * n, n, 1, V, transposed ? 1 : n, transposed ? n : 1, Y, n);
        memcpy(X + r0 * n, Y, sizeof(double) * nr * n);
    }
}

// ---------------------------------------------------------------- Coulomb and exchange
//
// The fitted integrals B have a row of nq fitting functions for every product
// mu >= nu, at mu (mu + 1) / 2 + nu. Orbitals O are n x no. In exchange, each fitting
// function Q has a weight w_Q (see core/fit.js).

// Multiply the elements for each fitting function, in all rows of Y, by its weight or the
// root of it
template <class R> static void weighRows(int rows, int nq, const double *w, bool root, R *Y) {
    Scope scope;
    R *c = temp<R>(nq);
    for (int q = 0; q < nq; q++) c[q] = (R)(root ? sqrt(w[q]) : w[q]);
    for (int r = 0; r < rows; r++) {
        R *__restrict y = Y + (size_t)r * nq;
        for (int q = 0; q < nq; q++) y[q] *= c[q];
    }
}

// Y_(mu,iQ) = sum_nu O_nu,i B_munu^Q, for the first nq of the all fitting functions in a
// row of B
template <class R> static void transformHalf(int n, int no, int nq, const double *B, const double *O, R *Y, int all) {
    const int N = NR<R>;
    Scope scope;
    R *po = temp<R>((double)n * (no + MR)), *pb = temp<R>((double)least(n, KC) * (nq + N));
    alignas(16) R out[MR * N];
    memset(Y, 0, sizeof(R) * n * no * nq);
    pack<MR>(no, n, O, 1, no, po);
    for (int mu = 0; mu < n; mu++, Y += no * nq) for (int k0 = 0; k0 < n; k0 += KC) {
        int kc = least(n - k0, KC);
        for (int k = 0; k < kc; k++) {                          // a pack() of rows that are far apart
            int nu = k0 + k, r = mu >= nu ? mu * (mu + 1) / 2 + nu : nu * (nu + 1) / 2 + mu;
            const double *b = B + r * all;
            for (int q = 0; q < nq; q += N) {
                R *__restrict to = pb + q * kc + k * N;
                int w = least(nq - q, N);
                if (w == N) for (int x = 0; x < N; x++) to[x] = b[q + x];
                else for (int x = 0; x < N; x++) to[x] = x < w ? b[q + x] : 0;
            }
        }
        for (int q = 0; q < nq; q += N) for (int i = 0; i < no; i += MR) {
            innermost<R>(kc, po + i * n + k0 * MR, pb + q * kc, out);
            addTile<R>(least(no - i, MR), least(nq - q, N), 1, out, Y + i * nq + q, nq);
        }
    }
}

API(void, halfTransform)(int n, int no, int nq, const double *B, const double *O, double *Y) { transformHalf(n, no, nq, B, O, Y, nq); }

template <class R> static void exchangeMatrix(int n, int no, int nq, const double *B, const double *w, const double *O, double *K) {
    Scope scope;
    int m = no * nq;
    R *Y = temp<R>((double)n * m);
    transformHalf(n, no, nq, B, O, Y, nq);
    weighRows(n * no, nq, w, true, Y);
    multiply<R>(n, m, n, 1, Y, m, 1, Y, 1, m, K, n, true);
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) K[i * n + j] = K[j * n + i];
}

// Exchange matrix K += sum_iQ Y_mu,iQ w_Q Y_nu,iQ. Single precision takes half the time,
// with errors of about 1e-7 of the largest terms.
API(void, exchange)(int single, int n, int no, int nq, const double *B, const double *w, const double *O, double *K) {
    if (single) exchangeMatrix<float>(n, no, nq, B, w, O, K);
    else exchangeMatrix<double>(n, no, nq, B, w, O, K);
}

// The same on a graphics processor (core/gpu.js) needs B, times the roots of the weights, as
// integers and a rest, in some unit. squares (n x nq) becomes sum_nu w_Q (B_munu^Q)^2. Returns the largest
// element of B with these roots.
API(double, sizeOfIntegrals)(int n, int nq, const double *B, const double *w, double *squares) {
    double most = 0;
    memset(squares, 0, sizeof(double) * n * nq);
    for (int mu = 0; mu < n; mu++) for (int nu = 0; nu <= mu; nu++, B += nq) {
        double *__restrict a = squares + (size_t)mu * nq, *__restrict b = squares + (size_t)nu * nq;
        for (int q = 0; q < nq; q++) {
            double x = B[q] * B[q] * w[q];
            most = x > most ? x : most;
            a[q] += x;
            if (mu != nu) b[q] += x;
        }
    }
    return sqrt(most);
}

// Rows of nq elements become rows of stride
API(void, splitIntegrals)(int rows, int nq, int stride, const double *B, const double *w, double unit, int *__restrict whole, float *__restrict rest) {
    Scope scope;
    double *c = temp<double>(nq);
    for (int q = 0; q < nq; q++) c[q] = sqrt(w[q]) / unit;
    memset(whole, 0, sizeof(int) * rows * stride);
    memset(rest, 0, sizeof(float) * rows * stride);
    for (int r = 0; r < rows; r++, B += nq, whole += stride, rest += stride) for (int q = 0; q < nq; q++) {
        double x = B[q] * c[q], y = __builtin_rint(x);
        whole[q] = (int)y;
        rest[q] = (float)(x - y);
    }
}

// ---------------------------------------------------------------- response
//
// Changes of the Fock matrix between orbitals, for i, j among the no occupied and a, b
// among the nv virtual ones, in single precision. Bij (i x j x Q) and Bai (a x i x Q) are
// the fitted integrals of pairs of orbitals. A vector x (nv x no) mixes virtual orbitals
// into the occupied ones.

// C += alpha A B as gemm, in single precision
API(void, gemmSingle)(int n, int m, int p, double alpha, const float *A, int rsa, int csa, const float *B, int rsb, int csb,
                      double *C, int ldc) {
    multiply<float>(n, m, p, alpha, A, rsa, csa, B, rsb, csb, C, ldc);
}

API(void, orbitalPairs)(int n, int no, int nv, int nq, const double *B, const double *O, const double *V, float *Bij, float *Bai) {
    Scope scope;
    int m = no * nq;
    float *Y = temp<float>((double)n * m);
    transformHalf(n, no, nq, B, O, Y, nq);
    memset(Bij, 0, sizeof(float) * no * m);
    memset(Bai, 0, sizeof(float) * nv * m);
    multiply<float>(no, n, m, 1, O, 1, no, Y, m, 1, Bij, m);
    multiply<float>(nv, n, m, 1, V, 1, nv, Y, m, 1, Bai, m);
}

// Minus the exchange for the changes C1 Ot + O C1t (sum) and C1 Ot - O C1t (difference) of
// a density, with C1 = V x: nv x no. Either may be null.
API(void, exchangeResponse)(int n, int no, int nv, int nq, const double *w, const double *B, const double *O, const double *V, const double *C1,
                            const float *Bij, const float *Bai, double *sum, double *difference) {
    Scope scope;
    int m = no * nq;
    float *Y1 = temp<float>((double)n * m), *B1 = zeroed<float>((double)no * m), *half = zeroed<float>((double)n * no);
    double *first = zeroed<double>((double)nv * no), *second = zeroed<double>((double)nv * no);
    transformHalf(n, no, nq, B, C1, Y1, nq);
    weighRows(n * no, nq, w, false, Y1);
    multiply<float>(no, n, m, 1, O, 1, no, Y1, m, 1, B1, m);
    multiply<float>(n, m, no, -1, Y1, m, 1, Bij, 1, m, half, no);
    multiply<float>(nv, n, no, 1, V, 1, nv, half, no, 1, first, no);
    multiply<float>(nv, m, no, -1, Bai, m, 1, B1, 1, m, second, no);
    if (sum) for (int i = 0; i < nv * no; i++) sum[i] += first[i] + second[i];
    if (difference) for (int i = 0; i < nv * no; i++) difference[i] += first[i] - second[i];
}

// The same for the density 2 O s Ot, with any matrix s, between two occupied orbitals (no x
// no) and between a virtual and an occupied one (nv x no)
API(void, exchangeWithin)(int no, int nv, int nq, const double *w, const double *s, const float *Bij, const float *Bai, double *oo, double *vo) {
    Scope scope;
    int m = no * nq;
    float *Z = zeroed<float>((double)no * m);
    for (int i = 0; i < no; i++) multiply<float>(no, no, nq, 1, s, no, 1, Bij + i * m, nq, 1, Z + i * m, nq);
    weighRows(no * no, nq, w, false, Z);
    multiply<float>(no, m, no, -2, Bij, m, 1, Z, 1, m, oo, no);
    multiply<float>(nv, m, no, -2, Bai, m, 1, Z, 1, m, vo, no);
}

// The matrices that give this exchange at once,
//     sum, difference (ai,bj) = -[(ab|ij) +- (aj|ib)],
// are stored for blocks a0 <= a < a1 and b < a1, which are (a1 - a0) no x a1 no. First,
// B_ab^Q = sum_mu V_mu,a Y_(mu,bQ) of a block, (a1 - a0) x a1 x Q
API(void, weighSingle)(int rows, int nq, const double *w, int root, float *Y) { weighRows(rows, nq, w, root, Y); }
API(void, halfTransformSingle)(int n, int nv, int nq, const double *B, int all, const double *V, float *Y) { transformHalf(n, nv, nq, B, V, Y, all); }

API(void, virtualPairs)(int n, int nv, int nq, int a0, int a1, const double *V, const float *Y, float *Bab) {
    memset(Bab, 0, sizeof(float) * (a1 - a0) * a1 * nq);
    multiply<float>(a1 - a0, n, a1 * nq, 1, V + a0, 1, nv, Y, nv * nq, 1, Bab, a1 * nq);
}

// Then, for some fitting functions at a time and B times the roots of the weights, parallel (ab x ij, with i >= j) += (ab|ij) and
// crossed (aj x bi) += (aj|bi)
API(void, addPairs)(int no, int a0, int a1, int nq, const float *Bab, const float *Bij, const float *Bai, float *parallel, float *crossed) {
    int rows = a1 - a0, pairs = no * (no + 1) / 2;
    multiply<float>(rows * a1, nq, pairs, 1, Bab, nq, 1, Bij, 1, nq, parallel, pairs);
    multiply<float>(rows * no, nq, a1 * no, 1, Bai + a0 * no * nq, nq, 1, Bai, 1, nq, crossed, a1 * no);
}

API(void, storePairs)(int no, int a0, int a1, const float *parallel, const float *crossed, float *sum, float *difference) {
    int pairs = no * (no + 1) / 2, width = a1 * no;
    for (int a = 0; a < a1 - a0; a++) for (int b = 0; b < a1; b++, parallel += pairs) for (int i = 0; i < no; i++) for (int j = 0; j < no; j++) {
        float p = parallel[i >= j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i], c = crossed[(a * no + j) * width + b * no + i];
        int at = (a * no + i) * width + b * no + j;
        sum[at] -= p + c;
        if (difference) difference[at] -= p - c;
    }
}

// y += M x for count vectors x and y, a distance ld apart, and a block of one of these
// matrices, which stands for the one on the other side of the diagonal too
API(void, applyPairs)(int count, int ld, int no, int a0, int a1, const float *M, const float *x, double *y) {
    int first = a0 * no, width = a1 * no, rows = width - first;
    multiply<float>(count, width, rows, 1, x, ld, 1, M, 1, width, y + first, ld);
    multiply<float>(count, rows, first, 1, x + first, ld, 1, M, width, 1, y, ld);
}
