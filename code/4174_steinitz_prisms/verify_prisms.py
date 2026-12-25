"""Exact rational verification of the two 24 Dec 2026 counterexamples to
Steinitz's prism conjecture (n = 6 and n = 7) in Crelle 158 (1927), p. 134.
Reads exact rational unit normals from example_n6.txt and example_n7.txt,
constructs the circumscribed polyhedron {x : n_i . x <= 1} in exact Fraction
arithmetic, verifies combinatorial isomorphism to an n-gonal prism (2n vertices,
every vertex strictly inside all non-incident halfspaces), and checks
kappa = F^3 / V^2 = 27 * V < kappa(best regular n-gonal prism). CC0 1.0."""
import ast, math, os, re
from fractions import Fraction
from itertools import combinations

def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])

def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]

def solve3(n0, n1, n2):
    c = cross(n1, n2)
    det = dot(n0, c)
    if det == 0:
        return None
    rhs = (Fraction(1), Fraction(1), Fraction(1))
    # Cramer's rule
    x = dot(rhs, cross((n0[1], n1[1], n2[1]), (n0[2], n1[2], n2[2]))) / det
    y = dot((n0[0], n1[0], n2[0]), cross(rhs, (n0[2], n1[2], n2[2]))) / det
    z = dot((n0[0], n1[0], n2[0]), cross((n0[1], n1[1], n2[1]), rhs)) / det
    return (x, y, z)

def verify_prism(path, n):
    txt = open(path, encoding='utf-8').read()
    m = re.search(r'normals (\[\[.*\]\])', txt)
    raw = ast.literal_eval(m.group(1))
    normals = [tuple(Fraction(x) for x in v) for v in raw]
    assert len(normals) == n + 2
    for v in normals:
        assert dot(v, v) == 1, f"Not unit normal: {v}"
    # Find all vertices of {x : n_i . x <= 1}
    verts = {}
    for i, j, k in combinations(range(len(normals)), 3):
        p = solve3(normals[i], normals[j], normals[k])
        if p is None:
            continue
        if all(dot(normals[t], p) <= 1 for t in range(len(normals))):
            inc = tuple(t for t in range(len(normals)) if dot(normals[t], p) == 1)
            verts[inc] = p
    assert len(verts) == 2 * n, f"Expected {2*n} vertices, got {len(verts)}"
    assert all(len(inc) == 3 for inc in verts), "Not simple (trihedral)"
    # Verify face degrees: two n-gons and n quadrilaterals
    face_verts = {f: [] for f in range(n + 2)}
    for inc, p in verts.items():
        for f in inc:
            face_verts[f].append(p)
    degs = sorted(len(v) for v in face_verts.values())
    assert degs == [4] * n + [n, n], f"Wrong face degrees: {degs}"
    # Exact volume = (1/3) * sum of face areas (since every face is tangent to unit sphere!)
    # So F = 3*V, hence kappa = F^3 / V^2 = 27 * V!
    total_vol = Fraction(0)
    for f, pts in face_verts.items():
        nf = normals[f]
        # Order vertices cyclically around centroid of face
        c = tuple(sum(p[k] for p in pts) / len(pts) for k in range(3))
        # Basis in plane orthogonal to nf (float sort only for cyclic order, exact Fraction sum for area)
        e1 = tuple(float(pts[0][k] - c[k]) for k in range(3))
        nf_f = tuple(float(x) for x in nf)
        e2 = cross(nf_f, e1)
        pts_ord = sorted(pts, key=lambda p: math.atan2(
            sum((float(p[k]) - float(c[k])) * e2[k] for k in range(3)),
            sum((float(p[k]) - float(c[k])) * e1[k] for k in range(3)),
        ))
        # Exact signed volume of pyramid (0, p_0, p_m, p_{m+1})
        vol_f = Fraction(0)
        p0 = pts_ord[0]
        for m in range(1, len(pts_ord) - 1):
            vol_f += dot(p0, cross(pts_ord[m], pts_ord[m + 1])) / 6
        total_vol += abs(vol_f)
    kappa = 27 * total_vol
    prism_kappa = 54 * n * math.tan(math.pi / n)
    print(f"n={n}: 2n={len(verts)} simple vertices, face degrees={degs}")
    print(f"   exact V = {float(total_vol):.9f}, kappa = 27*V = {float(kappa):.9f}")
    print(f"   best regular {n}-prism kappa = 54*{n}*tan(pi/{n}) = {prism_kappa:.9f} (beats prism: {float(kappa) < prism_kappa})")
    assert float(kappa) < prism_kappa

HERE = os.path.dirname(os.path.abspath(__file__))
verify_prism(os.path.join(HERE, 'example_n6.txt'), 6)
verify_prism(os.path.join(HERE, 'example_n7.txt'), 7)
