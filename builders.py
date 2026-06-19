"""Test spaces whose answer we already know.

The point: trust the ruler on spaces we understand BEFORE pointing it at a space
whose answer no one knows (Tier 6, the Backrooms). Every construction below was
adversarially verified (differential-geometry + topology lenses) before it was
written, and every expected number is derivable independently of the build.

  Tier 0  flat_grid   : no twist. Every loop reads identity.
  Tier 2  cone        : flat except a hidden apex; winding it turns the compass.
  Tier 3  noncommute  : SE(3) yaw/pitch — 'x then y' != 'y then x'.
  Tier 4  wormhole    : a glue edge; defect iff the mouths' frames disagree.
  Tier 4  one-way     : a door you can't (or can't symmetrically) walk back.
  Tier 4  cover       : a cyclic n-fold cover — wind n times to return.
"""
import numpy as np
from se2 import se2, se3, Rz, Ry, refl_x
from space import Space


# ---------- Tier 0 ----------
def flat_grid(n=4):
    sp = Space()
    for i in range(n):
        for j in range(n):
            if i + 1 < n:
                sp.add((i, j), (i + 1, j), se2(0, 1, 0))
            if j + 1 < n:
                sp.add((i, j), (i, j + 1), se2(0, 0, 1))
    return sp


# ---------- Tier 2 ----------
def cone(n=12, defect=0.6):
    """Regular n-gon ring around an apex; one 'seam' edge carries rotation=defect.
    A loop winding the apex reads rot=defect, trans=0; a loop not winding reads 0.
    Returns (space, apex_node, ring_loop)."""
    sp = Space()
    ang = 2 * np.pi / n
    p = [np.array([np.cos(k * ang), np.sin(k * ang)]) for k in range(n)]
    apex = "apex"
    for k in range(n):
        sp.add(apex, ("R", k), se2(0, p[k][0], p[k][1]))
    for k in range(n):
        a, b = ("R", k), ("R", (k + 1) % n)
        d = p[(k + 1) % n] - p[k]
        rot = defect if k == n - 1 else 0.0
        sp.add(a, b, se2(rot, d[0], d[1]))
    ring = [("R", k) for k in range(n)] + [("R", 0)]
    return sp, apex, ring


# ---------- Tier 3 : non-commutativity (SE(3) yaw/pitch) ----------
# The commutator loop s0->s1->s2->s3->s0 walks A B A^-1 B^-1.
COMM_LOOP = ("s0", "s1", "s2", "s3")


def noncommute(a=0.3, b=0.4):
    """A=yaw(Rz a), B=pitch(Ry b). [Rz,Ry] is a rotation about the third axis —
    a defect SE(2) cannot represent, which is exactly why this is its own tier."""
    sp = Space()
    A, B = se3(Rz(a)), se3(Ry(b))
    sp.add("s0", "s1", A)
    sp.add("s1", "s2", B)
    sp.add("s2", "s3", np.linalg.inv(A))
    sp.add("s3", "s0", np.linalg.inv(B))
    return sp, A, B


def noncommute_sameaxis(a=0.3, b=0.4):
    """CONTROL: both moves about Z -> they commute -> commutator = identity."""
    sp = Space()
    A, B = se3(Rz(a)), se3(Rz(b))
    sp.add("s0", "s1", A)
    sp.add("s1", "s2", B)
    sp.add("s2", "s3", np.linalg.inv(A))
    sp.add("s3", "s0", np.linalg.inv(B))
    return sp, A, B


def noncommute_flattrans():
    """CONTROL: two pure translations -> commute even in SE(3) -> identity."""
    sp = Space()
    A, B = se3(np.eye(3), [1, 0, 0]), se3(np.eye(3), [0, 1, 0])
    sp.add("s0", "s1", A)
    sp.add("s1", "s2", B)
    sp.add("s2", "s3", np.linalg.inv(A))
    sp.add("s3", "s0", np.linalg.inv(B))
    return sp, A, B


# ---------- Tier 4 : wormhole ----------
def corridor(N=6):
    """Flat hallway: N nodes, each edge a pure unit +x step. A tree, b1=0, no twist."""
    sp = Space()
    for i in range(N - 1):
        sp.add(i, i + 1, se2(0, 1, 0))
    return sp


def with_wormhole(N=6, W=None):
    """Corridor + one glue edge gluing the far ends N-1 <-> 0 by transform W."""
    sp = corridor(N)
    sp.add(N - 1, 0, se2(0, 0, 0) if W is None else W)
    return sp


def wormhole_cycle(N=6):
    return list(range(N)) + [0]


def is_wormhole_defect(N=6, W=None, tol=1e-9):
    """The CORRECTED Tier-4 certificate: a glue is a genuine defect iff the
    generating cycle's holonomy is nontrivial (the two mouths' developed frames
    disagree, so no global coordinate assignment exists). b1>0 and metric mismatch
    both FALSE-fire on a plain flat ring, so neither is the certificate."""
    from ruler import unreality
    r, t = unreality(with_wormhole(N, W), wormhole_cycle(N))
    return (r > tol) or (t > tol)


def flat_ring(n=6):
    """Negative control: an ordinary regular n-gon. b1=1 and metric mismatch>0,
    yet the loop CLOSES (holonomy identity) — so it is NOT a wormhole."""
    sp = Space()
    ang = 2 * np.pi / n
    for i in range(n):
        sp.add(i, (i + 1) % n, se2(ang, 1, 0))
    return sp


# ---------- Tier 4 : one-way passage ----------
def tier4_oneway():
    """O--A reciprocal control; A->B asymmetric (a way back exists but is not the
    inverse). Round-trip rotation defect 0.2 is invariant; the translation 4.165
    is only a fixed-frame regression value."""
    sp = Space()
    sp.add("O", "A", se2(0, 1, 0), reverse='inv')
    sp.add("A", "B", se2(0.5, 3.0, -2.0), reverse=se2(-0.3, 1.0, 0.0))
    return sp


def tier4_oneway_puretrans():
    """Asymmetric edge whose rotations CANCEL (0.3 + -0.3 = 0). The round-trip is
    then a pure translation, whose magnitude |t|=2.7095935320836637 IS a true
    gauge invariant (this is the construction to use when you want an
    independently-derivable translation number)."""
    sp = Space()
    sp.add("O", "A", se2(0, 1, 0), reverse='inv')
    sp.add("A", "B", se2(0.3, 2.0, 1.0), reverse=se2(-0.3, 0.5, -0.5))
    return sp


def tier4_trapdoor():
    """O--A reciprocal control; A->B strict one-way (no reverse). You fall through
    and cannot climb back: round-trip is undefined (None), not zero."""
    sp = Space()
    sp.add("O", "A", se2(0, 1, 0), reverse='inv')
    sp.add("A", "B", se2(0, 1, 0), reverse=None)
    return sp


# ---------- Tier 4 : cyclic n-fold cover ----------
def cover(n, m=6, step=1.0, delta=0.0):
    """n sheets x m ring nodes wired as ONE big (n*m)-cycle. Each edge turns by one
    m-gon exterior angle (so m steps trace a closed m-gon = 'one circuit'); the
    seam edge additionally advances the sheet k -> (k+1) mod n. After n circuits
    the sheet wraps to 0 — winding is mod n. delta=0 is the flat cover (holonomy
    identity; only the node/return-time exposes n); delta>0 rides Tier 2 on top."""
    sp = Space()
    dth = 2 * np.pi / m
    T_flat = se2(dth, step, 0.0)
    T_seam = se2(dth + delta, step, 0.0)
    for k in range(n):
        for j in range(m):
            a = (k, j)
            if j < m - 1:
                sp.add(a, (k, j + 1), T_flat)
            else:
                sp.add(a, ((k + 1) % n, 0), T_seam)
    return sp


# ---------- Tier 5 : non-orientable (Mobius) ----------
def mobius(n=6):
    """A ring of n nodes whose seam edge is a REFLECTION, not a rotation. Walk all
    the way around and your handedness is flipped — the loop holonomy is orientation
    -reversing (det of its linear block = -1). There is no consistent global left/
    right, so the coordinate SYSTEM itself fails (Tier 5), a strictly deeper break
    than a mere defect value. All other edges are plain unit steps so the reflection
    is the entire phenomenon."""
    sp = Space()
    for i in range(n - 1):
        sp.add(i, i + 1, se2(0, 1, 0))
    sp.add(n - 1, 0, refl_x())            # the seam flips orientation
    return sp


def mobius_loop(n=6):
    return list(range(n)) + [0]
