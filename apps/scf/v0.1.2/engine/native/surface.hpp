// Gaussian charges on the surface of a cavity, for a solvent (see core/solvent.js). A
// charge has the density (z^2 / pi)^(3/2) exp(-z^2 r^2); at holds x, y, z and z of each.

// Derivatives of the repulsion erf(z r) / r by r: a delta_kl + b x_k x_l is the second one,
// and a x_k the first
struct Radial { double value, a, b; };
static Radial radial(double z, double r2, int order) {
    double T[2] = {z * z * r2, z * z * r2}, s = 2 * z / sqrt(PI);
    V F[LMAX + 1];
    boys(order, T, F);
    return {s * low(F[0]), order > 0 ? -2 * s * z * z * low(F[1]) : 0, order > 1 ? 4 * s * z * z * z * z * low(F[2]) : 0};
}

static inline double joint(double y, double z) { return y * z / sqrt(y * y + z * z); }

// The repulsion between the charges, S, without the diagonal; and the integrals of each
// with the fitting functions, X (charges x naux)
API(void, surfaceIntegrals)(int count, const double *at, double *S, double *X) {
    for (int g = 0; g < count; g++) {
        const double *G = at + 4 * g;
        for (int h = 0; h < g; h++) {
            const double *H = at + 4 * h;
            double r2 = 0;
            for (int k = 0; k < 3; k++) r2 += (G[k] - H[k]) * (G[k] - H[k]);
            S[g * count + h] = S[h * count + g] = radial(joint(G[3], H[3]), r2, 0).value;
        }
        double *row = X + (size_t)g * naux, p = G[3] * G[3], s = pow(p / PI, 1.5);
        hermiteFit(0, p, G, row);
        for (int P = 0; P < naux; P++) row[P] *= s;
    }
}

// Derivatives of the potential at each charge when it moves alone, by the atom C that its
// source is on: field (charges x 3 atoms). The sources are the nuclei, a density of the
// electrons with coefficients c, and the charges q times a factor. Also sums over the
// charges on each atom, owner: fit (3 atoms x naux), of the derivatives of q X; and if hess
// is not null, it gets the second derivatives of the energy of the charges, where that
// among themselves is multiplied by the factor.
API(void, surfaceDerivatives)(int count, const double *at, const int *owner, const double *q, const double *c, double factor,
                              double *field, double *fit, double *hess) {
    int n3 = 3 * natom, order = hess ? 2 : 1;
    Scope scope;
    double *H = temp<double>((double)NH(order) * naux);
    memset(field, 0, sizeof(double) * count * n3);
    memset(fit, 0, sizeof(double) * n3 * naux);
    for (int g = 0; g < count; g++) {
        const double *G = at + 4 * g;
        double *f = field + g * n3;
        int A = owner[g];
        auto second = [&](int C, int k, int l, double v) {
            hess[(3 * A + k) * n3 + 3 * A + l] += v;
            hess[(3 * C + k) * n3 + 3 * C + l] += v;
            hess[(3 * A + k) * n3 + 3 * C + l] -= v;
            hess[(3 * C + k) * n3 + 3 * A + l] -= v;
        };
        // A source with a charge z at x, and the weight of its energy
        auto source = [&](int C, const double *x, double exponent, double z, double weight) {
            double d[3], r2 = 0;
            for (int k = 0; k < 3; k++) { d[k] = G[k] - x[k]; r2 += d[k] * d[k]; }
            Radial r = radial(exponent, r2, order);
            for (int k = 0; k < 3; k++) f[3 * C + k] += z * r.a * d[k];
            if (hess && C != A) for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++)
                second(C, k, l, weight * q[g] * z * ((k == l ? r.a : 0) + r.b * d[k] * d[l]));
        };
        for (int C = 0; C < natom; C++) source(C, xyz + 4 * C, G[3], xyz[4 * C + 3], 1);
        for (int h = 0; h < count; h++) if (h != g) source(owner[h], at + 4 * h, joint(G[3], at[4 * h + 3]), factor * q[h], 0.5);
        double p = G[3] * G[3], s = pow(p / PI, 1.5);
        hermiteFit(order, p, G, H);
        for (int k = 0; k < 3; k++) {
            const double *row = H + UP[0][k] * naux;
            axpy(s * q[g], row, fit + (3 * A + k) * naux, naux);
            for (int C = 0; C < natom; C++) {
                int p0 = auxAtom[C], np = auxAtom[C + 1] - p0;
                f[3 * C + k] -= s * dot(row + p0, c + p0, np);
                if (hess && C != A) for (int l = 0; l < 3; l++) second(C, k, l, -s * q[g] * dot(H + UP[UP[0][k]][l] * naux + p0, c + p0, np));
            }
        }
    }
}
