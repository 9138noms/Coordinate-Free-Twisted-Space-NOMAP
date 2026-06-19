"""Rigid-motion transforms — the per-edge local frame-change.

The project rides on one fact: a 'twisted space' is encoded as a *connection* —
every local step carries a rigid motion. Compose the steps around a closed loop
and the deviation of the result from the identity is the space's unreality,
measured without ever assigning a global coordinate.

SE(2) (3x3) carries Tiers 0/2/4. Tier 3 (non-commutativity) provably cannot live
in SE(2) — two translations always commute, and the only SE(2) commutator (move
vs turn) has zero rotation defect — so it needs the SE(3)/SO(3) lift (4x4), where
yaw-then-pitch != pitch-then-yaw. Both sizes share inv() and the Space/ruler logic;
only the dev/accessor functions dispatch on matrix size.
"""
import numpy as np


# ---------- SE(2) : the plane ----------
def se2(theta, dx=0.0, dy=0.0):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s, dx],
                     [s,  c, dy],
                     [0., 0., 1.]])


def rot_of(T):
    return float(np.arctan2(T[1, 0], T[0, 0]))      # (-pi, pi]


def trans_of(T):
    return float(T[0, 2]), float(T[1, 2])


def dev(T):
    """SE(2) deviation from identity: (|rotation| rad, translation magnitude)."""
    dx, dy = trans_of(T)
    return abs(rot_of(T)), float(np.hypot(dx, dy))


# ---------- SE(3) : the lift for Tier 3 ----------
def Rx(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]], float)


def Ry(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]], float)


def Rz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], float)


def se3(R, t=(0.0, 0.0, 0.0)):
    M = np.eye(4)
    M[:3, :3] = R
    M[:3, 3] = t
    return M


def rotdef3(M):
    """SO(3) rotation angle of the rotation block, in [0, pi] (always >= 0)."""
    R = M[:3, :3]
    return float(np.arccos(np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0)))


def transdef3(M):
    return float(np.linalg.norm(M[:3, 3]))


def dev3(M):
    """SE(3) deviation from identity: (SO(3) rotation angle, translation magnitude)."""
    return rotdef3(M), transdef3(M)


# ---------- shared ----------
def inv(T):
    return np.linalg.inv(T)                          # works for 3x3 and 4x4


def DEV(M):
    """Dimension-agnostic deviation-from-identity (dispatches SE(2) / SE(3))."""
    return dev3(M) if M.shape[0] == 4 else dev(M)


# ---------- Tier 5 : orientation-reversing (non-orientable) ----------
def refl_x():
    """Reflection across the x-axis as a 3x3 motion — an ORIENTATION-REVERSING
    isometry (det of its linear block = -1). A Mobius seam carries one of these:
    walk around and your handedness flips, so no consistent left/right can exist."""
    return np.array([[1., 0., 0.],
                     [0., -1., 0.],
                     [0., 0., 1.]])


def orient(M):
    """Sign of the determinant of the linear (rotation) block: +1 keeps handedness,
    -1 flips it. A loop whose holonomy has orient < 0 is non-orientable (Tier 5)."""
    k = M.shape[0] - 1
    return float(np.sign(np.linalg.det(M[:k, :k])))
