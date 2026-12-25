"""08_canes.py: Verification and comparison diagram for Question 8 (Qin Jiushao, 1247 — Bamboo Girths).

Measures lengths in units of one cane diameter d = 1 (disk radius r = 1/2).
By Steiner's formula, the shortest taut string around n non-overlapping unit-diameter disks
with centre convex hull P has length Per(H) = Per(P) + pi, and encloses area
Area(H) = Area(P) + Per(P)/2 + pi/4.

Usage:
    python -X utf8 -B 08_canes.py            verify Qin's arithmetic, small n, and centered hexagonal n
    python -X utf8 -B 08_canes.py --plot     also regenerate 08_canes.png in the same directory
"""
import math
import os
import sys
import numpy as np
from scipy.spatial import ConvexHull

SQRT3 = math.sqrt(3.0)
E_VEC = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
S_VEC = [(1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2), (2, -1)]


def lat_xy(i, j):
    """Map triangular-lattice integer coordinates (i, j) to Euclidean (x, y) with nearest spacing 1."""
    return (i + 0.5 * j, 0.5 * SQRT3 * j)


def check_packing(pts):
    """Return (n, min_dist, centre_hull_perim, centre_hull_area, string_length, enclosed_area)."""
    P = np.asarray(pts, dtype=float)
    n = len(P)
    if n <= 1:
        return n, math.inf, 0.0, 0.0, math.pi, math.pi / 4.0
    diff = P[:, None, :] - P[None, :, :]
    d2 = np.sum(diff * diff, axis=-1)
    np.fill_diagonal(d2, math.inf)
    md = float(np.sqrt(np.min(d2)))
    if n == 2:
        L = 2.0 * md
        return n, md, L, 0.0, math.pi + L, L / 2.0 + math.pi / 4.0
    h = ConvexHull(P)
    v = P[h.vertices]
    L = float(np.sum(np.linalg.norm(np.diff(np.vstack([v, v[0]]), axis=0), axis=1)))
    A = float(h.volume)  # in 2D, ConvexHull.volume is area
    return n, md, L, A, math.pi + L, A + 0.5 * L + math.pi / 4.0


def exact_lattice_hull_expr(ij_list):
    """Exact radical expression for the convex-hull perimeter of triangular-lattice points."""
    P = np.array([lat_xy(i, j) for i, j in ij_list], dtype=float)
    h = ConvexHull(P)
    verts = [ij_list[idx] for idx in h.vertices]
    sq_counts = {}
    for k in range(len(verts)):
        i1, j1 = verts[k]
        i2, j2 = verts[(k + 1) % len(verts)]
        di, dj = i2 - i1, j2 - j1
        d2 = di * di + di * dj + dj * dj
        m, sf = 1, d2
        for f in range(2, int(math.isqrt(sf)) + 1):
            while sf % (f * f) == 0:
                m *= f
                sf //= (f * f)
        sq_counts[sf] = sq_counts.get(sf, 0) + m
    parts = ([f"{sq_counts[1]}"] if 1 in sq_counts else []) + [
        f"{sq_counts[r]}*sqrt({r})" for r in sorted(sq_counts) if r != 1
    ]
    val = sum(c * math.sqrt(r) for r, c in sq_counts.items())
    return " + ".join(parts), val, verts


def oler_isoperimetric_lb(n):
    """Lower bound on centre-hull perimeter L from Oler (1961) / Folkman-Graham (1969)
    n <= (2/sqrt(3))*A + (1/2)*L + 1 combined with A <= L^2 / (4*pi)."""
    if n <= 1:
        return 0.0
    a = 1.0 / (2.0 * math.pi * SQRT3)
    b = 0.5
    c = -(n - 1)
    return (-b + math.sqrt(b * b - 4.0 * a * c)) / (2.0 * a)


def hex_lattice_points(b):
    """All triangular-lattice points inside or on the closed convex hexagon with CCW side lengths b=(b0..b5)."""
    verts = []
    x, y = 0, 0
    for k, bk in enumerate(b):
        verts.append((x, y))
        x += bk * E_VEC[k][0]
        y += bk * E_VEC[k][1]
    assert (x, y) == (0, 0), f"Hexagon side lengths {b} do not close: {(x, y)}"
    xs = [v[0] for v in verts]
    ys = [v[1] for v in verts]
    pts = []
    for i in range(min(xs), max(xs) + 1):
        for j in range(min(ys), max(ys) + 1):
            ok = True
            for k in range(6):
                x1, y1 = verts[k]
                x2, y2 = verts[(k + 1) % 6]
                if (x2 - x1) * (j - y1) - (y2 - y1) * (i - x1) < 0:
                    ok = False
                    break
            if ok:
                pts.append((i, j))
    return pts, verts


def clip_corners(b, corner_steps):
    """Start from hexagon b=(b0..b5) and apply a list of 6 corner cuts.
    Each corner_steps[k] is a tuple of primitive step pairs (du, dv) moving along the cut at corner k,
    where corner k lies between edge k (direction E_VEC[k]) and edge k+1 (direction E_VEC[(k+1)%6]).
    """
    pts_full, hex_verts = hex_lattice_points(b)
    removed = set()
    for k, steps in enumerate(corner_steps):
        if not steps:
            continue
        # Corner k is hex_verts[(k + 1) % 6], with incoming edge -E_VEC[k] and outgoing edge +E_VEC[(k + 1) % 6]
        cx, cy = hex_verts[(k + 1) % 6]
        eA = (-E_VEC[k][0], -E_VEC[k][1])
        eB = (E_VEC[(k + 1) % 6][0], E_VEC[(k + 1) % 6][1])
        # Build chain in local (u, v) coordinates from (p, 0) to (0, q)
        p = sum(du for du, _ in steps)
        u, v = p, 0
        chain = [(u, v)]
        for du, dv in steps:
            u -= du
            v += dv
            chain.append((u, v))
        # Mark all lattice points in the corner wedge strictly on the (0,0) side of the chain
        # Inverse basis from (dx, dy) = u*eA + v*eB:
        det = eA[0] * eB[1] - eA[1] * eB[0]
        for i, j in pts_full:
            dx, dy = i - cx, j - cy
            uu = (dx * eB[1] - dy * eB[0]) / det
            vv = (eA[0] * dy - eA[1] * dx) / det
            if uu < -1e-9 or vv < -1e-9:
                continue
            for m in range(len(chain) - 1):
                x1, y1 = chain[m]
                x2, y2 = chain[m + 1]
                if (x2 - x1) * (vv - y1) - (y2 - y1) * (uu - x1) > 1e-9:
                    removed.add((i, j))
                    break
    kept = [pt for pt in pts_full if pt not in removed]
    return kept, sorted(removed), pts_full


def build_witnesses():
    """Explicit triangular-lattice witnesses beating regular hexagons for n=61, 91, 127, 169."""
    specs = {
        7:   ((1, 1, 1, 1, 1, 1), [(), (), (), (), (), ()]),
        19:  ((2, 2, 2, 2, 2, 2), [(), (), (), (), (), ()]),
        37:  ((3, 3, 3, 3, 3, 3), [(), (), (), (), (), ()]),
        61:  ((4, 4, 5, 3, 5, 4), [((1, 1),), ((1, 1),), ((1, 1),), ((1, 1),), (), ()]),
        91:  ((5, 5, 6, 4, 6, 5), [((1, 1),), ((1, 1),), ((1, 1),), ((1, 1),), ((1, 1),), ()]),
        127: ((6, 6, 7, 5, 7, 6), [((1, 1),)] * 6),
        169: ((7, 7, 8, 7, 7, 8), [((2, 1), (1, 1)), ((1, 1), (1, 1)), ((1, 1), (1, 1)), ((1, 1), (1, 1)), ((1, 1),), ((1, 1),)]),
    }
    out = {}
    for target_n, (b, cuts) in specs.items():
        kept, rem, full = clip_corners(b, cuts)
        assert len(kept) == target_n, f"Expected {target_n}, got {len(kept)}"
        out[target_n] = (kept, rem, full, b, cuts)
    return out


def verify_all():
    print("=== 1. QIN JIUSHAO (1247), VOL. 9 PART 1, PROBLEM 74 (UNITS 60.9-60.12) ===")
    for name, outside, bundles, expected_total in [
        ("Gui bamboo (筀竹)", 36, 1151, 146177),
        ("Water bamboo (水竹)", 42, 1223, 206687),
    ]:
        k = outside // 6
        per_bundle = 1 + 3 * k * (k + 1)
        assert per_bundle == 1 + outside * (outside + 6) // 12
        total = bundles * per_bundle
        assert total == expected_total
        print(f"  {name}: outside={outside} (k={k}), canes/bundle={per_bundle}, "
              f"{bundles} bundles -> {total:,} canes (matches Qin)")
    # Reeds: 3065 * 50^2 / 55^2
    num, den = 3065 * 50 * 50, 55 * 55
    q, r = divmod(num, den)
    g = math.gcd(r, den)
    assert (q, r // g, den // g) == (2533, 7, 121)
    print(f"  Reeds (蘆): 3065 * (50/55)^2 = {q} + {r//g}/{den//g} bundles (matches Qin)")

    print("\n=== 2. SMALL n = 1..6 (EXACT OPTIMA TO n=5; CONJECTURED n=6) ===")
    # Three optimal classes for n=5 (Ayala Hoffmann & Henry Vilaxa, Aug 2026, arXiv:2608.06513, Thm 6.1)
    pent_angle = 2 * math.pi / 5
    r_pent = 0.5 / math.sin(math.pi / 5)
    small_cases = [
        ("n=1 (single cane)", [(0, 0)]),
        ("n=2 (pair)", [(0, 0), (1, 0)]),
        ("n=3 (equilateral triangle)", [(0, 0), (1, 0), (0.5, SQRT3 / 2)]),
        ("n=4 (square / rhombus)", [(0, 0), (1, 0), (1, 1), (0, 1)]),
        ("n=5 X12 (rigid trapezoid)", [lat_xy(0, 0), lat_xy(1, 0), lat_xy(2, 0), lat_xy(0, 1), lat_xy(1, 1)]),
        ("n=5 X10 (square+triangle, 1-dof)", [(0, 0), (1, 0), (1, 1), (0, 1), (1 + SQRT3 / 2, 0.5)]),
        ("n=5 X11 (regular pentagon, 2-dof)", [(r_pent * math.cos(k * pent_angle), r_pent * math.sin(k * pent_angle)) for k in range(5)]),
        ("n=6 (7-hex minus 1 corner)", [lat_xy(i, j) for i, j in [(0,0),(1,0),(0,1),(-1,1),(-1,0),(0,-1)]]),
    ]
    for label, pts in small_cases:
        n, md, L, A, P_str, A_enc = check_packing(pts)
        assert md >= 1.0 - 1e-12
        print(f"  {label:35s}: min_d={md:.6f} | L={L:.6f} | string=pi+{L:.6f}={P_str:.6f}")

    print("\n=== 3. CENTERED HEXAGONAL NUMBERS n = 3k(k+1)+1 (LATTICE HEXAGON VS CORNER-CLIPPED) ===")
    witnesses = build_witnesses()
    for k in range(1, 8):
        n = 3 * k * (k + 1) + 1
        hex_pts, _ = hex_lattice_points((k, k, k, k, k, k))
        assert len(hex_pts) == n
        _, md_h, L_h, A_h, P_h, AE_h = check_packing([lat_xy(i, j) for i, j in hex_pts])
        kept, rem, full, b, cuts = witnesses[n]
        _, md_c, L_c, A_c, P_c, AE_c = check_packing([lat_xy(i, j) for i, j in kept])
        assert md_h >= 1.0 - 1e-12 and md_c >= 1.0 - 1e-12
        expr, exact_L, _ = exact_lattice_hull_expr(kept)
        assert abs(L_c - exact_L) < 1e-12
        lb = oler_isoperimetric_lb(n)
        print(f"  k={k}, n={n:3d}: hex L={L_h:2.0f} (P={P_h:.3f}, Area={AE_h:.3f}) | "
              f"clipped L={L_c:.6f} = {expr:22s} (P={P_c:.3f}, save={L_h-L_c:.4f}, dArea={AE_c-AE_h:+.3f}) | "
              f"Oler-iso LB={lb:.4f}")
    return witnesses


def make_plot(witnesses):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, PathPatch
    from matplotlib.path import Path

    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["font.family"] = "STIXGeneral"

    INK = "#782016"       # matches gift.sty \definecolor{ink}{RGB}{120,32,22}
    BAMBOO_FILL = "#EFE6D0"
    BAMBOO_EDGE = "#7A6A4F"
    GHOST_FILL = "#F8ECEA"
    GHOST_EDGE = "#B9736B"
    HULL_FILL = "#FBF7F2"

    def outer_parallel_path(pts, r=0.5, arc_pts=24):
        """Exact Minkowski sum boundary (straight tangents + circular arcs of radius r) of conv(pts) + D_r."""
        P = np.asarray(pts, dtype=float)
        h = ConvexHull(P)
        V = P[h.vertices]  # CCW order
        m = len(V)
        normals = []
        for k in range(m):
            e = V[(k + 1) % m] - V[k]
            e = e / np.linalg.norm(e)
            normals.append(np.array([e[1], -e[0]]))  # outward for CCW
        poly = []
        for k in range(m):
            n_prev = normals[(k - 1) % m]
            n_curr = normals[k]
            a1 = math.atan2(n_prev[1], n_prev[0])
            a2 = math.atan2(n_curr[1], n_curr[0])
            if a2 < a1:
                a2 += 2.0 * math.pi
            angs = np.linspace(a1, a2, arc_pts)
            for a in angs:
                poly.append(V[k] + r * np.array([math.cos(a), math.sin(a)]))
        poly.append(poly[0])
        codes = [Path.MOVETO] + [Path.LINETO] * (len(poly) - 2) + [Path.CLOSEPOLY]
        return Path(poly, codes), V

    hex_ij, _ = hex_lattice_points((6, 6, 6, 6, 6, 6))
    P_hex = np.array([lat_xy(i, j) for i, j in hex_ij], dtype=float)
    P_hex -= P_hex.mean(axis=0)

    kept_ij, rem_ij, _, _, _ = witnesses[127]
    P_clip = np.array([lat_xy(i, j) for i, j in kept_ij], dtype=float)
    shift = P_clip.mean(axis=0)
    P_clip -= shift
    P_rem = np.array([lat_xy(i, j) for i, j in rem_ij], dtype=float) - shift

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.65), dpi=300)
    fig.patch.set_facecolor("white")

    panels = [
        (axes[0], P_hex, None,
         "Regular hexagon (127 canes)",
         r"$\mathrm{string} = \pi + 36 \approx 39.142$"),
        (axes[1], P_clip, P_rem,
         "Six corners clipped (127 canes)",
         r"$\mathrm{string} = \pi + 25 + 6\sqrt{3} \approx 38.534$"),
    ]

    lim_x = 7.15
    lim_y = 6.95
    for ax, P, P_ghost, title, subtitle in panels:
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_xlim(-lim_x, lim_x)
        ax.set_ylim(-lim_y, lim_y + 0.15)

        path, V = outer_parallel_path(P, r=0.5)
        ax.add_patch(PathPatch(path, facecolor=HULL_FILL, edgecolor=INK, lw=1.65, zorder=2))

        if P_ghost is not None:
            for x, y in P_ghost:
                ax.add_patch(Circle((x, y), 0.485, facecolor=GHOST_FILL, edgecolor=GHOST_EDGE,
                                    lw=0.85, ls=(0, (2.2, 1.8)), zorder=1))

        hull_set = set(map(tuple, np.round(V, 6)))
        for x, y in P:
            is_v = (round(x, 6), round(y, 6)) in hull_set
            ax.add_patch(Circle((x, y), 0.485,
                                facecolor="#E4D4B0" if is_v else BAMBOO_FILL,
                                edgecolor=BAMBOO_EDGE, lw=0.55, zorder=3))

        ax.add_patch(PathPatch(path, facecolor="none", edgecolor=INK, lw=1.65, zorder=4))

        if P_ghost is not None:
            m = len(V)
            for k in range(m):
                p1, p2 = V[k], V[(k + 1) % m]
                d = np.linalg.norm(p2 - p1)
                if abs(d - SQRT3) < 1e-4:
                    e = (p2 - p1) / d
                    n_out = np.array([e[1], -e[0]])
                    q1, q2 = p1 + 0.5 * n_out, p2 + 0.5 * n_out
                    ax.plot([q1[0], q2[0]], [q1[1], q2[1]], color="#C0392B", lw=2.3, solid_capstyle="round", zorder=5)

        ax.text(0.5, 1.075, title, transform=ax.transAxes, ha="center", va="bottom",
                fontsize=11.0, fontweight="bold", color="#1A1A1A")
        ax.text(0.5, 1.005, subtitle, transform=ax.transAxes, ha="center", va="bottom",
                fontsize=10.5, color="#2B2B2B")

    fig.subplots_adjust(left=0.01, right=0.99, top=0.85, bottom=0.01, wspace=0.02)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "08_canes.png")
    fig.savefig(out_path, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"\nSaved comparison diagram: {out_path}")


if __name__ == "__main__":
    w = verify_all()
    if "--plot" in sys.argv:
        make_plot(w)
