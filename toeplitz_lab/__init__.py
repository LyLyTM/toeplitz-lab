"""toeplitz-lab: exact-arithmetic toy on dominant eigenvectors of Toeplitz
covariance matrices, inspired only by the abstract of arXiv:2612.41330.

Exact parts (Fraction): Toeplitz/circulant entries, Rayleigh quotients of
rectangular and parabolic envelopes, Dirichlet (spectral second-moment)
energies, kappa = a_p * m^2 ordering and clusters, trace/Frobenius sums,
corner-difference norms, Gershgorin bounds.

Float parts (labelled as such): Jacobi eigensolver, sine envelopes,
trigonometric eigenvalues, angles, perturbation sensitivity.
"""
import math
from fractions import Fraction as F

__all__ = [
    "toeplitz", "ar1_cov", "tridiag_cov", "narrowband_cov",
    "circulant_tridiag", "rayleigh_exact", "rayleigh_float",
    "rect_envelope", "parabolic_envelope", "sine_envelope",
    "dirichlet_energy_exact", "sine_dirichlet_energy",
    "kappa_order", "kappa_clusters", "trace_exact", "frobenius_sq_exact",
    "corner_diff_sq_exact", "gershgorin_bounds",
    "ar1_spectrum_max", "ar1_curvature", "tridiag_eigenvalues",
    "jacobi_eig", "angle_between", "subspace_angle_top2",
    "perturb", "ones_rq_ar1_closed", "power_lambda", "ar1_cov_float",
    "ar1_matvec_float", "ar1_rq_float",
]


# ---------- matrices (exact) ----------

def toeplitz(first_row):
    """Symmetric Toeplitz matrix from first row r[0..N-1] (exact entries)."""
    n = len(first_row)
    return [[first_row[abs(i - j)] for j in range(n)] for i in range(n)]


def ar1_cov(n, rho):
    """AR(1) covariance R_ij = rho^|i-j|, rho a Fraction."""
    rho = F(rho)
    return toeplitz([rho ** k for k in range(n)])


def tridiag_cov(n, a):
    """Covariance with r0=1, r1=a, r_k=0 for k>=2 (PSD iff |a|<=1/2)."""
    a = F(a)
    row = [F(1)] + ([a] if n > 1 else []) + [F(0)] * max(0, n - 2)
    return toeplitz(row)


def narrowband_cov(n, rho, omega0):
    """Float covariance r_k = rho^k cos(k omega0): real narrowband peak."""
    return [[rho ** abs(i - j) * math.cos(abs(i - j) * omega0)
             for j in range(n)] for i in range(n)]


def circulant_tridiag(n, a):
    """Circulant version of tridiag_cov: adds corner entries a."""
    a = F(a)
    m = tridiag_cov(n, a)
    if n > 2:
        m[0][n - 1] = a
        m[n - 1][0] = a
    return m


# ---------- Rayleigh quotients ----------

def rayleigh_exact(mat, vec):
    num = sum(vec[i] * mat[i][j] * vec[j]
              for i in range(len(vec)) for j in range(len(vec)))
    den = sum(x * x for x in vec)
    return F(num) / F(den)


def rayleigh_float(mat, vec):
    num = sum(vec[i] * float(mat[i][j]) * vec[j]
              for i in range(len(vec)) for j in range(len(vec)))
    den = sum(x * x for x in vec)
    return num / den


def ones_rq_ar1_closed(n, rho):
    """Closed form of the all-ones Rayleigh quotient for AR(1), exact.

    sum_ij rho^|i-j| = n + 2 * sum_{k=1}^{n-1} (n-k) rho^k, divided by n.
    """
    rho = F(rho)
    total = F(n) + 2 * sum((n - k) * rho ** k for k in range(1, n))
    return total / n


# ---------- envelopes ----------

def rect_envelope(n):
    return [F(1)] * n


def parabolic_envelope(n):
    """f_k = (k+1)(N-k): rational stand-in for the half-sine envelope."""
    return [F((k + 1) * (n - k)) for k in range(n)]


def sine_envelope(n, m=1):
    """Float sin(m pi k/(N+1)), k=1..N: minimum-bias multitaper envelope."""
    return [math.sin(m * math.pi * (k + 1) / (n + 1)) for k in range(n)]


def dirichlet_energy_exact(vec):
    """sum (f_{k+1}-f_k)^2 / sum f_k^2 with f_0=f_{N+1}=0, exact.

    This is the spectral second moment of the baseband envelope: for a
    spectrum S(w) ~ Smax - c w^2 near the peak, the power deficit of the
    envelope filter is ~ c * this energy.
    """
    ext = [F(0)] + [F(x) for x in vec] + [F(0)]
    num = sum((ext[i + 1] - ext[i]) ** 2 for i in range(len(ext) - 1))
    den = sum(F(x) ** 2 for x in vec)
    return num / den


def sine_dirichlet_energy(n, m=1):
    """Float: 2 - 2cos(m pi/(N+1)) ~ (m pi/(N+1))^2."""
    return 2 - 2 * math.cos(m * math.pi / (n + 1))


# ---------- kappa ordering (multi-peak) ----------

def kappa_order(curvatures, m_max):
    """Sorted [(kappa, peak_index, m)] for kappa = a_p * m^2, exact.

    curvatures: list of Fractions a_p in S(w) ~ Smax - a_p (w-w_p)^2.
    The j-th eigenvalue deficit is ~ kappa_j pi^2/(N+1)^2.
    """
    items = []
    for p, a in enumerate(curvatures):
        for m in range(1, m_max + 1):
            items.append((F(a) * m * m, p, m))
    return sorted(items)


def kappa_clusters(curvatures, m_max):
    """Groups of (peak, m) sharing the same kappa: clustered eigenvalues
    whose individual eigenvectors are not identified, only the eigenspace."""
    groups = {}
    for kappa, p, m in kappa_order(curvatures, m_max):
        groups.setdefault(kappa, []).append((p, m))
    return {k: v for k, v in sorted(groups.items()) if len(v) > 1}


# ---------- exact matrix summaries ----------

def trace_exact(mat):
    return sum(F(mat[i][i]) for i in range(len(mat)))


def frobenius_sq_exact(mat):
    return sum(F(x) ** 2 for row in mat for x in row)


def corner_diff_sq_exact(n, a):
    """||circulant - Toeplitz||_F^2 for the tridiagonal case: 2 a^2."""
    c = circulant_tridiag(n, a)
    t = tridiag_cov(n, a)
    return sum((c[i][j] - t[i][j]) ** 2 for i in range(n) for j in range(n))


def gershgorin_bounds(mat):
    """Exact (lo, hi) Gershgorin bound for all eigenvalues."""
    lo, hi = None, None
    for i, row in enumerate(mat):
        radius = sum(abs(F(row[j])) for j in range(len(row)) if j != i)
        centre = F(row[i])
        lo = centre - radius if lo is None else min(lo, centre - radius)
        hi = centre + radius if hi is None else max(hi, centre + radius)
    return lo, hi


# ---------- spectra (float / closed form) ----------

def ar1_spectrum_max(rho):
    """S(0) = (1+rho)/(1-rho) for AR(1) with unit variance, exact."""
    rho = F(rho)
    return (1 + rho) / (1 - rho)


def ar1_curvature(rho):
    """c in S(w) ~ Smax - c w^2 near w=0, exact: Smax*rho/(1-rho)^2."""
    rho = F(rho)
    return ar1_spectrum_max(rho) * rho / (1 - rho) ** 2


def tridiag_eigenvalues(n, a):
    """Float eigenvalues 1 + 2a cos(k pi/(N+1)), k=1..N, descending."""
    return sorted((1 + 2 * float(a) * math.cos(k * math.pi / (n + 1))
                   for k in range(1, n + 1)), reverse=True)


# ---------- float eigensolver & sensitivity ----------

def jacobi_eig(mat):
    """Float Jacobi eigensolver for symmetric matrices.

    Returns (eigenvalues descending, eigenvectors as lists)."""
    n = len(mat)
    a = [[float(mat[i][j]) for j in range(n)] for i in range(n)]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(100):
        off = sum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        if off < 1e-26:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-15:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = math.copysign(1.0, theta) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1.0 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p] = c * vkp - s * vkq
                    v[k][q] = s * vkp + c * vkq
    idx = sorted(range(n), key=lambda i: -a[i][i])
    return [a[i][i] for i in idx], [[v[k][i] for k in range(n)] for i in idx]


def angle_between(u, v):
    """Float angle in radians between two vectors (sign-insensitive)."""
    dot = abs(sum(x * y for x, y in zip(u, v)))
    nu = math.sqrt(sum(x * x for x in u))
    nv = math.sqrt(sum(y * y for y in v))
    return math.acos(min(1.0, dot / (nu * nv)))


def subspace_angle_top2(vecs_a, vecs_b):
    """Largest principal angle between span(vecs_a[:2]) and span(vecs_b[:2]),
    float, via the 2x2 Gram matrix of cross inner products."""
    def orthonormal(vecs):
        out = []
        for v in vecs:
            w = list(v)
            for u in out:
                d = sum(x * y for x, y in zip(w, u))
                w = [x - d * y for x, y in zip(w, u)]
            norm = math.sqrt(sum(x * x for x in w))
            out.append([x / norm for x in w])
        return out
    A = orthonormal(vecs_a[:2])
    B = orthonormal(vecs_b[:2])
    # singular values of A^T B from eigenvalues of (A^T B)(A^T B)^T
    M = [[sum(A[i][k] * B[j][k] for k in range(len(A[0]))) for j in range(2)]
         for i in range(2)]
    G = [[sum(M[i][k] * M[j][k] for k in range(2)) for j in range(2)]
         for i in range(2)]
    tr = G[0][0] + G[1][1]
    det = G[0][0] * G[1][1] - G[0][1] * G[1][0]
    disc = max(0.0, tr * tr / 4 - det)
    lam_min = tr / 2 - math.sqrt(disc)
    return math.acos(min(1.0, math.sqrt(max(0.0, lam_min))))


def perturb(mat, eps):
    """Deterministic symmetric perturbation eps * sin(i*7+j*13) style noise,
    float: a stand-in for covariance estimation error."""
    n = len(mat)
    return [[float(mat[i][j]) + eps * math.sin(7 * i + 13 * j + 1) *
             math.cos(3 * i - 5 * j) if i != j else float(mat[i][j])
             for j in range(n)] for i in range(n)]


def ar1_cov_float(n, rho):
    rho = float(rho)
    return [[rho ** abs(i - j) for j in range(n)] for i in range(n)]


def power_lambda(mat, iters=2000):
    """Float top eigenvalue by power iteration (matrices here are PSD
    with a positive top eigenvector, so plain iteration converges)."""
    n = len(mat)
    v = [1.0] * n
    lam_old = 0.0
    for _ in range(iters):
        w = [sum(float(mat[i][j]) * v[j] for j in range(n)) for i in range(n)]
        norm = math.sqrt(sum(x * x for x in w))
        v = [x / norm for x in w]
        lam = rayleigh_float(mat, v)
        if abs(lam - lam_old) < 1e-13:
            break
        lam_old = lam
    return lam


def ar1_matvec_float(rho, vec):
    """O(N) product R v for AR(1) covariance via forward/backward passes:
    (Rv)_i = sum_j rho^|i-j| v_j."""
    rho = float(rho)
    n = len(vec)
    fwd = [0.0] * n
    acc = 0.0
    for i in range(n):
        acc = vec[i] + rho * acc
        fwd[i] = acc
    out = [0.0] * n
    acc = 0.0
    for i in range(n - 1, -1, -1):
        acc = vec[i] + rho * acc
        out[i] = fwd[i] + acc - vec[i]
    return out


def ar1_rq_float(rho, vec):
    rv = ar1_matvec_float(rho, vec)
    return sum(x * y for x, y in zip(vec, rv)) / sum(x * x for x in vec)
