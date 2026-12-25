"""Method-of-moments starter computation for the electrostatic capacitance C
of the conducting unit cube [0,1]^3 (Dirichlet's lost solution, Weber 1897).
Uses the 48-fold octahedral symmetry O_h so only ~N^2/8 unknowns are solved per grid N.
Exact value (Helsing & Perfekt 2013; Abraham & GPT-6 Astra 2026): C = 0.66067815409956799915...
CC0 1.0."""
import math
import numpy as np

def self_integral(h):
    # Exact integral of 1/|r| over [-h/2, h/2]^2 divided by h^2: (4/h) * ln(1 + sqrt(2))
    return 4.0 * math.log(1.0 + math.sqrt(2.0)) / h

def cube_capacitance(N):
    # Divide each of the 6 unit faces into N x N sub-squares of side h = 1/N.
    # By O_h symmetry, all 6 faces are equivalent and each face has 8-fold symmetry,
    # so unique unknowns are (i, j) with 0 <= i <= j < N//2 (for even N).
    assert N % 2 == 0
    h = 1.0 / N
    half = N // 2
    # All 6*N^2 panel centers on [-1/2, 1/2]^3
    coords = (np.arange(N) + 0.5) * h - 0.5
    u, v = np.meshgrid(coords, coords, indexing='ij')
    u, v = u.ravel(), v.ravel()
    o = np.full_like(u, 0.5)
    faces = [
        np.stack([o, u, v], axis=1), np.stack([-o, u, v], axis=1),
        np.stack([u, o, v], axis=1), np.stack([u, -o, v], axis=1),
        np.stack([u, v, o], axis=1), np.stack([u, v, -o], axis=1),
    ]
    pts = np.vstack(faces)  # (6*N^2, 3)

    # Map each point on any face to its symmetry orbit index (i <= j < half)
    # Using sorted absolute coordinates excluding the 0.5 face coordinate
    abs_p = np.abs(pts)
    s = np.sort(abs_p, axis=1)  # s[:,2] == 0.5; s[:,0] <= s[:,1] < 0.5
    idx0 = np.floor((s[:, 0] / h) + 1e-9).astype(int)
    idx1 = np.floor((s[:, 1] / h) + 1e-9).astype(int)
    # Representative pairs (a, b) with 0 <= a <= b < half
    reps = [(a, b) for a in range(half) for b in range(a, half)]
    rep_map = {pair: k for k, pair in enumerate(reps)}
    orb = np.array([rep_map[(a, b)] for a, b in zip(idx0, idx1)])
    m = len(reps)

    # Representative observation points on face z = +0.5
    rep_pts = np.array([[(a + 0.5) * h, (b + 0.5) * h, 0.5] for a, b in reps])
    # Pairwise distances (m, 6*N^2)
    diff = rep_pts[:, None, :] - pts[None, :, :]
    dist = np.linalg.norm(diff, axis=2)
    diag_val = self_integral(h)
    with np.errstate(divide='ignore'):
        K = np.where(dist < 1e-12, diag_val, 1.0 / dist) * (h * h)

    # Compress columns by symmetry orbit
    A = np.zeros((m, m))
    mult = np.zeros(m)
    for k in range(m):
        mask = (orb == k)
        mult[k] = np.sum(mask)
        A[:, k] = np.sum(K[:, mask], axis=1)

    sigma = np.linalg.solve(A, np.ones(m))
    C = float(np.dot(sigma, mult) * (h * h))
    return C

vals = []
for N in [8, 12, 16, 20, 24]:
    c = cube_capacitance(N)
    vals.append((N, c))
    print(f"N={N:2d} ({6*N*N:4d} panels, {N//2*(N//2+1)//2:2d} unknowns): C = {c:.7f}")

# Simple Richardson extrapolation in h = 1/N from N=20 and N=24
N1, C1 = vals[-2]
N2, C2 = vals[-1]
C_ext = (N2 * C2 - N1 * C1) / (N2 - N1)
print(f"Linear h-extrapolation (N={N1},{N2}): C ~= {C_ext:.7f} (reference: 0.6606782)")
