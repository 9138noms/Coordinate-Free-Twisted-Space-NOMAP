"""The ruler — invariants over a coordinate-free space.

It cannot measure position; there is none. It measures what closed paths do to a
frame (holonomy) and what the directed graph allows (reachability). Each tier has
its own honest detector, and each comes with the caveat the verifiers insisted on:

  Tier 2/4-wormhole : holonomy = dev(loop). The wormhole CERTIFICATE is a
                      nontrivial loop holonomy (the two glued mouths' developed
                      frames disagree) — NOT merely 'a cycle exists' (a flat ring
                      has a cycle too) and NOT metric mismatch (a flat ring has
                      that too).
  Tier 3            : commutator holonomy A B A^-1 B^-1. rotdef alone is order-
                      blind (arccos is even), so 'order matters' is witnessed by
                      the PAIR (rotdef>0, ||BA-AB||>0), never rotdef alone.
  Tier 4 one-way    : round-trip defect dev(T_AB @ T_BA). Only the rotation part
                      and the binary 'D != I' are gauge-invariant; the translation
                      magnitude is frame-dependent unless the rotation cancels.
  Tier 4 cover      : forward return time read from the REAL graph (not a hand
                      rule). It is winding-sign-blind, so the sign witness
                      (one circuit -> sheet 1, needs n>=3) is the bug-catcher.
"""
import numpy as np
from se2 import DEV, dev, rot_of


def walk(space, nodes):
    """Compose frame-changes along a node path. Returns None if any edge is absent
    (the path is not traversable — e.g. crossing a one-way door backwards)."""
    M = None
    for a, b in zip(nodes[:-1], nodes[1:]):
        T = space.edge_to(a, b)
        if T is None:
            return None
        M = T if M is None else M @ T
    return M


def holonomy(space, loop):
    assert loop[0] == loop[-1], f"holonomy needs a closed loop: {loop[0]} ... {loop[-1]}"
    return walk(space, loop)


def unreality(space, loop):
    """(rotation defect, translation defect) of a closed loop, or None if the loop
    is not traversable."""
    M = holonomy(space, loop)
    return None if M is None else DEV(M)


# ---------- Tier 3: non-commutativity ----------
def commutator_holonomy(space, s0, s1, s2, s3):
    """Holonomy of the commutator loop s0->s1->s2->s3->s0 = A B A^-1 B^-1."""
    return walk(space, [s0, s1, s2, s3, s0])


# ---------- Tier 4: one-way / reciprocity ----------
def roundtrip_defect(space, a, b):
    """dev(T_AB @ T_BA): how far 'out the door and straight back' lands from
    'never moved'. None if there is no way back (strict one-way)."""
    Tab, Tba = space.edge_to(a, b), space.edge_to(b, a)
    if Tab is None or Tba is None:
        return None
    return DEV(Tab @ Tba)


def reachable(space, src):
    seen, stack = {src}, [src]
    while stack:
        x = stack.pop()
        for n in space.neighbors(x):
            if n not in seen:
                seen.add(n)
                stack.append(n)
    return seen


def oneway(space, a, b):
    """True iff b is reachable from a but a is NOT reachable from b (a trap)."""
    return (b in reachable(space, a)) and (a not in reachable(space, b))


# ---------- Tier 4: wormhole side measures (secondary, NOT the certificate) ----------
def betti1(space):
    """First Betti number (cycle rank) over the undirected edge set: E - V + C.
    A secondary topological note — it counts cycles, which a plain ring also has,
    so it is NOT a wormhole certificate. (Dedups parallel edges: doubled-door
    wormholes are out of scope.)"""
    V = set(space.nodes())
    und = set()
    for a in space.nodes():
        for b in space.neighbors(a):
            if a != b:
                und.add(frozenset((a, b)))
    parent = {v: v for v in V}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for e in und:
        u, v = tuple(e)
        parent[find(u)] = find(v)
    C = len({find(v) for v in V})
    return len(und) - len(V) + C


def developed_length(space, nodes):
    """The agent's odometer: sum of local step magnitudes (coordinate-free).
    None if the path is not traversable."""
    total = 0.0
    for a, b in zip(nodes[:-1], nodes[1:]):
        T = space.edge_to(a, b)
        if T is None:
            return None
        total += float(np.hypot(T[0, 2], T[1, 2]))
    return total


# ---------- Tier 4: cyclic n-fold cover (graph-faithful) ----------
def cover_forward(space, node, m):
    """The forward successor of a cover node (k, j), read from the REAL graph:
    within a sheet it is (k, j+1); at the seam (j=m-1) it is the neighbor whose
    ring index is 0 — whichever sheet the actual edge leads to."""
    k, j = node
    if j < m - 1:
        nxt = (k, j + 1)
    else:
        cands = [b for b in space.neighbors(node) if b[1] == 0 and b != node]
        nxt = cands[0]
    return nxt if space.edge_to(node, nxt) is not None else None


def forward_path(space, start, m, circuits):
    path, cur = [start], start
    for _ in range(circuits * m):
        cur = cover_forward(space, cur, m)
        path.append(cur)
    return path


def forward_return_time(space, start, m):
    """Number of circuits before the forward orbit returns to start — read from
    the graph, so a seam-wiring bug actually breaks it. (Sign-blind: pair it with
    the one-circuit landing-sheet check, which needs n>=3.)"""
    cur, steps, limit = start, 0, len(space.nodes()) + 2
    while True:
        cur = cover_forward(space, cur, m)
        steps += 1
        if cur == start:
            return steps // m
        if steps > limit:
            raise RuntimeError("forward orbit never returned")
