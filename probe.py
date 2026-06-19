"""The blind probe — direction 2.

Drop an agent into a space it knows NOTHING about. It senses only locally: the
moves available at its current node, and the frame-change each move applies (its
odometry / compass). It explores, integrates a tentative global frame along a
spanning tree, and reads the loop-closure residuals. From those residuals alone —
never told which space it is — it names HOW the space is twisted.

This is coordinate-free SLAM whose residual IS the signal. It is the engine for
the climb to Tier 6: in a consistency-collapsed space the residuals will not be
stable and the frame assignment will not exist, and THAT failure is the reading.

  py -3.12 probe.py     # run the blind probe on all known spaces, check vs truth

What the probe distinguishes, blind:
  FLAT           every loop closes        -> globally coordinatizable, no unreality
  ROT_HOLONOMY   loop returns, compass turned (rotational)     -> Tier 2 (cone)
  TRANS_HOLONOMY loop returns off-position (translational)      -> Tier 4 wormhole
  NONPLANAR      holonomy needs a 3rd rotation axis (SE(3))     -> Tier 3
  ONEWAY         an edge has no / a non-inverse reverse         -> Tier 4 one-way
  COVER          two distinct nodes share one integrated frame  -> Tier 4 cover
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

from collections import deque

import numpy as np
from se2 import inv, DEV, se2, orient
from builders import (flat_grid, cone, noncommute, with_wormhole,
                      tier4_oneway, tier4_trapdoor, cover, mobius)

TOL = 1e-6


def shortest_cycle_through(space, a, b):
    """The shortest cycle that uses edge (a,b): the edge, plus the shortest path
    b->...->a that avoids the direct chord. Returns [a, b, ..., a], or None.
    Its length localizes the defect — short = a local/point defect, long = a
    non-local / topological one."""
    prev = {b: None}
    q = deque([b])
    while q:
        x = q.popleft()
        if x == a:
            break
        for nb in space.neighbors(x):
            if {x, nb} == {a, b}:                # skip the direct chord
                continue
            if nb not in prev:
                prev[nb] = x
                q.append(nb)
    if a not in prev:
        return None
    path = [a]
    while path[-1] != b:
        path.append(prev[path[-1]])
    path.reverse()
    return [a] + path


def _dim(space):
    for a in space.nodes():
        ns = space.neighbors(a)
        if ns:
            return space.edge_to(a, ns[0]).shape[0]
    return 3


def explore(space, start):
    """BFS over out-edges. Integrate a tentative global frame F along the spanning
    tree (F[child] = F[parent] @ edge). Returns frames, tree-parent links, order."""
    dim = _dim(space)
    F = {start: np.eye(dim)}
    parent = {start: (None, None)}
    order, queue = [start], [start]
    while queue:
        a = queue.pop(0)
        for b in space.neighbors(a):
            if b not in F:
                T = space.edge_to(a, b)
                F[b] = F[a] @ T
                parent[b] = (a, T)
                order.append(b)
                queue.append(b)
    return F, parent, order


def _chain(parent, x):
    c = [x]
    while parent[x][0] is not None:
        x = parent[x][0]
        c.append(x)
    return c


def tree_dist(parent, a, b):
    ca, cb = _chain(parent, a), _chain(parent, b)
    pos = {x: i for i, x in enumerate(cb)}
    for i, x in enumerate(ca):
        if x in pos:
            return i + pos[x]
    return -1


def probe(space, start):
    """The blind reading. Returns {tag, category, measurements} — derived only from
    what the agent could sense, never from ground truth."""
    F, parent, order = explore(space, start)
    dim = _dim(space)

    # --- reciprocity: can every step be undone? ---
    nonrecip = []
    for a in order:
        for b in space.neighbors(a):
            Tab, Tba = space.edge_to(a, b), space.edge_to(b, a)
            if Tba is None:
                nonrecip.append((a, b, "strict"))
            elif not np.allclose(Tba, inv(Tab), atol=1e-9):
                nonrecip.append((a, b, "asym"))

    # --- loop-closure residuals (non-tree edges) ---
    tree = set()
    for b, (a, _) in parent.items():
        if a is not None:
            tree.add((a, b))
            tree.add((b, a))
    residuals = []
    for a in order:
        for b in space.neighbors(a):
            if (a, b) in tree or b not in F:
                continue
            R = inv(F[a] @ space.edge_to(a, b)) @ F[b]
            residuals.append(((a, b), R))
    if residuals:
        (glue, Rstar) = max(residuals, key=lambda x: sum(DEV(x[1])))
        rstar, tstar = DEV(Rstar)
        glue_span = tree_dist(parent, glue[0], glue[1])
    else:
        rstar, tstar, glue, glue_span = 0.0, 0.0, None, 0

    # --- orientation: does any loop flip handedness? (Tier 5, non-orientable) ---
    nonorient = [e for e, R in residuals if orient(R) < 0]

    # --- frame collisions: two distinct places, one integrated frame = multivalued ---
    classes = {}
    for node, M in F.items():
        classes.setdefault(tuple(np.round(M, 6).ravel()), []).append(node)
    multiplicity = max(len(v) for v in classes.values())

    # --- localization (B-step 2): which edges / how tight a cycle carries it ---
    if nonrecip:
        carrier = (nonrecip[0][0], nonrecip[0][1])
        cyc_len = 0
    elif glue is not None and (rstar > TOL or tstar > TOL or nonorient):
        carrier = glue
        cyc = shortest_cycle_through(space, glue[0], glue[1])
        cyc_len = (len(cyc) - 1) if cyc else 0
    else:
        carrier, cyc_len = None, 0
    locality = "n/a" if not cyc_len else ("LOCAL" if cyc_len <= 4 else f"NON-LOCAL/{cyc_len}")

    m = dict(reach=len(F), residuals=len(residuals), holo_rot=round(rstar, 6),
             holo_trans=round(tstar, 6), frame_mult=multiplicity,
             carrier=carrier, cycle=cyc_len, where=locality)

    # Decision order matters, and follows hard-won lessons:
    #  * a reflection in the holonomy (orient < 0) reads rot~0/trans~0 to dev(), so
    #    it would masquerade as FLAT — check ORIENTATION before flatness.
    #  * rotation defect is gauge-INVARIANT; translation is gauge junk when rotation
    #    is nonzero (the screw centre moves). So read ROTATION before translation.
    #  * a frame collision only means a COVER when the connection is FLAT; on a
    #    non-flat space the same collision is just path-dependent integration.
    if nonrecip:
        kind = "strict" if any(k == "strict" for *_, k in nonrecip) else "asymmetric"
        return dict(tag="ONEWAY", category=f"NON-RECIPROCAL / ONE-WAY ({kind})", m=m)
    if nonorient:
        return dict(tag="NONORIENT",
                    category="NON-ORIENTABLE (Mobius-like) — handedness flips on a loop; "
                             "no global left/right", m=m)
    if rstar < TOL and tstar < TOL:                       # flat connection
        if multiplicity > 1:
            return dict(tag="COVER",
                        category=f"MULTIVALUED / COVER, winding n = {multiplicity}", m=m)
        return dict(tag="FLAT", category="FLAT — globally coordinatizable, no unreality", m=m)
    if rstar > TOL:                                       # rotational (gauge-invariant)
        if dim == 4:
            return dict(tag="NONPLANAR",
                        category=f"NON-PLANAR HOLONOMY — needs a 3rd rotation axis; defect {rstar:.4f}", m=m)
        return dict(tag="ROT_HOLONOMY",
                    category=f"ROTATIONAL HOLONOMY (cone-like), defect {rstar:.4f} rad", m=m)
    return dict(tag="TRANS_HOLONOMY",                     # pure translation (rotation cancelled)
                category=f"TRANSLATIONAL HOLONOMY (wormhole-like), defect {tstar:.4f}", m=m)


def main():
    print("== BLIND PROBE — agent names how each unknown space is twisted ==\n")
    cases = [
        ("flat_grid",   flat_grid(4),               (0, 0),  "FLAT"),
        ("cone",        cone(12, 0.6)[0],           "apex",  "ROT_HOLONOMY"),
        ("noncommute",  noncommute(0.3, 0.4)[0],    "s0",    "NONPLANAR"),
        ("wormhole",    with_wormhole(6, se2(0, 0, 0)), 0,   "TRANS_HOLONOMY"),
        ("one-way asym", tier4_oneway(),            "O",     "ONEWAY"),
        ("trapdoor",    tier4_trapdoor(),           "O",     "ONEWAY"),
        ("cover n=3",   cover(3, 6),                (0, 0),  "COVER"),
        ("mobius",      mobius(6),                  0,       "NONORIENT"),
    ]
    allok = True
    for name, sp, start, truth in cases:
        r = probe(sp, start)
        ok = (r["tag"] == truth)
        allok = allok and ok
        mm = r["m"]
        print(f"  [{'OK' if ok else 'XX'}] {name:<13s} -> {r['category']}")
        print(f"        where: carrier={mm['carrier']} cycle_len={mm['cycle']} "
              f"({mm['where']})   reach={mm['reach']}")
    print("\nRESULT:",
          "ALL CORRECT — the blind probe reads every twist." if allok
          else "MISREAD present.")


if __name__ == "__main__":
    main()
