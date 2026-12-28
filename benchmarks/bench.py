"""12 tables for toeplitz-lab. Run: python3 benchmarks/bench.py

Exact Fraction tables are marked [exact]; float tables [float].
"""
import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from fractions import Fraction as F
from toeplitz_lab import *


def show(title, rows):
    print(f"\n== {title} ==")
    for r in rows:
        print(" ", r)


# 1 Dirichlet energy: rectangular vs parabolic vs sine envelope [exact+float]
rows = []
for n in [4, 8, 16, 32, 64]:
    rect = dirichlet_energy_exact(rect_envelope(n))
    parab = dirichlet_energy_exact(parabolic_envelope(n))
    rows.append(f"N={n} rect={rect}={float(rect):.5f} parab={parab}={float(parab):.5f} "
                f"sine={sine_dirichlet_energy(n):.5f} rect/sine={float(rect)/sine_dirichlet_energy(n):.2f} "
                f"parab*(N+1)^2={float(parab)*(n+1)**2:.3f} (limit 10, sine pi^2={math.pi**2:.3f})")
show("1. Spectral second moment of envelopes [exact rect/parab, float sine]", rows)

# 2 Tridiagonal Toeplitz: exact sine eigenvectors, deficit scaling [float]
rows = []
for n in [8, 16, 32, 64, 128]:
    lam = tridiag_eigenvalues(n, F(1, 2))
    rows.append(f"N={n} lam1={lam[0]:.6f} lam2={lam[1]:.6f} gap={lam[0]-lam[1]:.6f} "
                f"(2-lam1)*(N+1)^2={(2-lam[0])*(n+1)**2:.4f} -> pi^2/2={math.pi**2/2:.4f} "
                f"gap*(N+1)^2={(lam[0]-lam[1])*(n+1)**2:.4f} -> 3pi^2/2={3*math.pi**2/2:.4f}")
show("2. Tridiagonal a=1/2: eigenvalue deficit and gap scale as 1/(N+1)^2 [float]", rows)

# 3 Circulant vs Toeplitz (tridiagonal): corner diff exact, eigenvalue gap [exact+float]
rows = []
for n in [8, 16, 32, 64]:
    cd = corner_diff_sq_exact(n, F(1, 2))
    lam_t = tridiag_eigenvalues(n, F(1, 2))[0]
    rows.append(f"N={n} ||circ-toep||_F^2={cd} circ lam_max=2 exact (ones vector) "
                f"toep lam1={lam_t:.6f} gap={2-lam_t:.6f}")
show("3. Circulant approximation overstates lam_max [exact corner, float lam]", rows)

# 4 AR(1): ones (rectangular/circulant) RQ exact vs sine RQ vs true lam1 [exact+float]
rows = []
for rho in [F(1, 2), F(9, 10), F(99, 100)]:
    smax = ar1_spectrum_max(rho)
    for n in [16, 64]:
        mat = ar1_cov(n, rho)
        ones = rayleigh_exact(mat, rect_envelope(n))
        sine = rayleigh_float(mat, sine_envelope(n))
        lam1 = power_lambda(mat)
        rows.append(f"rho={rho} N={n} Smax={smax} onesRQ={float(ones):.4f} sineRQ={sine:.4f} "
                    f"lam1={lam1:.4f} winner={'sine' if sine>float(ones) else 'rect'}")
show("4. Rectangular vs sine envelope on AR(1) covariance [exact ones, float sine/lam1]", rows)

# 5 AR(1) deficit scaling vs curvature prediction c*pi^2 [float]
rows = []
for rho in [F(1, 2), F(9, 10)]:
    c = ar1_curvature(rho)
    smax = float(ar1_spectrum_max(rho))
    for n in [16, 32, 64]:
        lam1 = power_lambda(ar1_cov_float(n, rho))
        rows.append(f"rho={rho} N={n} (Smax-lam1)*(N+1)^2={(smax-lam1)*(n+1)**2:.2f} "
                    f"predicted c*pi^2={float(c)*math.pi**2:.2f} c={c}")
show("5. AR(1) top-eigenvalue deficit vs curvature prediction [float]", rows)

# 6 kappa ordering, single peak vs multi-peak with clusters [exact]
rows = []
for curvs in [[F(1)], [F(1), F(4)], [F(1), F(4), F(9)], [F(1, 2), F(2), F(9, 2)]]:
    order = kappa_order(curvs, 4)[:8]
    rows.append(f"a={curvs} first8={[(str(k),p,m) for k,p,m in order]} "
                f"clusters={ {str(k):v for k,v in kappa_clusters(curvs,4).items()} }")
show("6. kappa = a_p*m^2 ordering and eigenvalue clusters [exact]", rows)

# 7 Narrowband real peak: cos/sine pair, phase invariance, rect comparison [float]
rows = []
for rho in [0.95, 0.99]:
    n, w0 = 64, 1.0
    mat = narrowband_cov(n, rho, w0)
    ev, _ = jacobi_eig(mat)
    env = sine_envelope(n)
    rqs = [rayleigh_float(mat, [env[k] * math.cos(w0 * (k + 1) + phi)
                                 for k in range(n)])
           for phi in [i * math.pi / 8 for i in range(8)]]
    rect = rayleigh_float(mat, [math.cos(w0 * (k + 1)) for k in range(n)])
    rows.append(f"rho={rho} lam1={ev[0]:.4f} lam2={ev[1]:.4f} lam3={ev[2]:.4f} "
                f"sine-phase RQ in [{min(rqs):.4f},{max(rqs):.4f}] rectRQ={rect:.4f}")
show("7. Narrowband peak: clustered top pair, phase nearly free [float]", rows)

# 8 Finite-N crossover: sine beats rect only when N >> correlation length [float]
rows = []
for rho in [F(1, 2), F(4, 5), F(9, 10), F(19, 20), F(99, 100)]:
    cross = None
    for n in range(4, 2001):
        if ar1_rq_float(rho, sine_envelope(n)) > ar1_rq_float(rho, [1.0] * n):
            cross = n
            break
    rows.append(f"rho={rho} corr-length 1/(1-rho)={float(1/(1-rho)):.0f} "
                f"first N where sine>rect: {cross}")
show("8. Sine-envelope crossover N vs correlation length [float]", rows)

# 9 Estimation-error sensitivity: sample eigenvector vs closed-form sine [float]
rows = []
n, rho = 32, F(1, 2)
mat = ar1_cov(n, rho)
ev, vecs = jacobi_eig(mat)
sine = sine_envelope(n)
sine_rq = rayleigh_float(mat, sine)
for eps in [0.01, 0.05, 0.2]:
    ev_p, vecs_p = jacobi_eig(perturb(mat, eps))
    ang1 = angle_between(vecs[0], vecs_p[0])
    ang2 = subspace_angle_top2(vecs, vecs_p)
    sample_rq_true = rayleigh_float(mat, vecs_p[0])
    rows.append(f"eps={eps} angle(top1)={ang1:.4f} rad angle(top2 subspace)={ang2:.4f} "
                f"sample-vec true RQ={sample_rq_true:.4f} sine true RQ={sine_rq:.4f} lam1={ev[0]:.4f} gap12={ev[0]-ev[1]:.4f}")
show("9. Perturbed covariance: eigenvector rotation vs fixed sine filter [float]", rows)

# 10 Exact summaries: trace, Frobenius, Gershgorin vs true extremes [exact+float]
rows = []
for rho in [F(1, 2), F(9, 10)]:
    n = 16
    mat = ar1_cov(n, rho)
    lo, hi = gershgorin_bounds(mat)
    ev = jacobi_eig(mat)[0]
    rows.append(f"rho={rho} N={n} trace={trace_exact(mat)} ||R||_F^2={float(frobenius_sq_exact(mat)):.4f} "
                f"sum lam^2={sum(x*x for x in ev):.4f} Gershgorin=[{lo},{hi}] "
                f"true=[{ev[-1]:.4f},{ev[0]:.4f}] Smax={ar1_spectrum_max(rho)}")
show("10. Trace/Frobenius identities and Gershgorin slack [exact+float]", rows)

# 11 Parabolic envelope RQ on tridiagonal vs sine (exact eigenvector) [exact+float]
rows = []
for n in [8, 16, 32, 64]:
    mat = tridiag_cov(n, F(1, 2))
    parab = rayleigh_exact(mat, parabolic_envelope(n))
    rect = rayleigh_exact(mat, rect_envelope(n))
    lam1 = tridiag_eigenvalues(n, F(1, 2))[0]
    rows.append(f"N={n} rectRQ={rect}={float(rect):.5f} parabRQ={float(parab):.5f} "
                f"lam1(sine)={lam1:.5f} parab deficit*(N+1)^2={(2-float(parab))*(n+1)**2:.3f} "
                f"sine deficit*(N+1)^2={(2-lam1)*(n+1)**2:.3f}")
show("11. Parabolic envelope nearly matches sine on tridiagonal [exact+float]", rows)

# 12 Higher modes m=2,3: deficit multiplies by m^2 [float]
rows = []
n = 64
mat = tridiag_cov(n, F(1, 2))
for m in [1, 2, 3, 4]:
    rq = rayleigh_float(mat, sine_envelope(n, m))
    rows.append(f"m={m} RQ={rq:.6f} (2-RQ)*(N+1)^2={(2-rq)*(n+1)**2:.3f} "
                f"predicted m^2*pi^2/2={m*m*math.pi**2/2:.3f} "
                f"dirichlet={sine_dirichlet_energy(n,m):.6f}")
show("12. Sine modes m: deficit ~ m^2 (kappa ordering in one peak) [float]", rows)
