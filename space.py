"""A space with no global coordinates.

There are only nodes and the local rigid-motion frame-change carried by each
directed edge. The agent may consult an edge it stands on; it may never ask
'where am I' in absolute terms.

An edge's REVERSE comes in three modes (Tier-4 one-way-ness):
  reverse='inv'   reciprocal (default; the reverse is the true inverse)   Tier 0-3
  reverse=None    strict one-way / trapdoor (no way back at all)          Tier 4
  reverse=<mat>   asymmetric (a way back exists but is NOT the inverse)    Tier 4

An edge's TRANSFORM is usually a fixed matrix (Tiers 0-5: the connection is
FIXED, so holonomy is a repeatable value). For Tier 6 (consistency collapse) an
edge may instead carry a CALLABLE T(ctx) evaluated fresh on every crossing, where
ctx exposes a seeded rng (-> non-determinism), a global clock (-> time-varying),
and this edge's visit count (-> observer effect). Fixed-matrix edges behave
byte-for-byte as before. Parallel edges between the same pair are allowed (over-
determination -> contradiction), inspected via edges_to / stored.
"""
import numpy as np
from se2 import inv


class Ctx:
    """The entire new surface area for dynamic edges. Exactly three fields:
    ctx.rng -> non-determinism, ctx.clock -> time-varying, ctx.visit -> observer."""
    def __init__(self, rng, clock, visit):
        self.rng = rng
        self.clock = clock
        self.visit = visit


class Space:
    def __init__(self, seed=0):
        self.adj = {}                       # node -> list of (neighbor, T)  (T: matrix or callable)
        self.stored = []                    # one (a, b, T) per add() — asserted constraints, no auto-inverse
        self.rng = np.random.default_rng(seed)
        self._visits = {}                   # per directed edge: crossings so far
        self.clock = 0                      # global step
        self.frozen = False                 # hold the clock (observer-vs-drift probe)
        self._frozen_clock = 0

    def _store(self, a, b, T):
        self.adj.setdefault(a, []).append((b, T))
        self.adj.setdefault(b, [])          # ensure the target exists as a node

    def add(self, a, b, T, reverse='inv', bidir=None):
        if bidir is not None:               # back-compat: bidir=True->'inv', False->None
            reverse = 'inv' if bidir else None
        if callable(T) and reverse == 'inv':
            raise ValueError("a callable edge needs reverse=None (a function cannot be pre-inverted)")
        self._store(a, b, T)
        self.stored.append((a, b, T))
        if reverse is None:
            return
        if isinstance(reverse, str) and reverse == 'inv':
            self._store(b, a, inv(T))       # reciprocal (fixed edges only)
        else:
            self._store(b, a, reverse)      # asymmetric explicit reverse

    def edge_to(self, a, b):
        for (n, T) in self.adj.get(a, []):
            if n != b:
                continue
            if not callable(T):             # fixed edge — numerically identical to before
                if not self.frozen:
                    self.clock += 1
                return T
            k = (a, b)
            clk = self._frozen_clock if self.frozen else self.clock
            ctx = Ctx(self.rng, clk, self._visits.get(k, 0))   # visit = count BEFORE this crossing
            M = T(ctx)                       # may return a matrix OR None (None = edge absent now -> rewire)
            self._visits[k] = self._visits.get(k, 0) + 1        # visits ALWAYS advance (observer probe)
            if not self.frozen:
                self.clock += 1
            return M
        return None

    def edges_to(self, a, b):
        """All asserted transforms for the directed pair (a, b) — length 1 normally,
        length >= 2 for an over-determined (contradictory) pair."""
        return [T for (x, y, T) in self.stored if (x, y) == (a, b)]

    def neighbors(self, a):
        return [n for (n, _) in self.adj.get(a, [])]

    def nodes(self):
        return list(self.adj.keys())
