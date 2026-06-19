"""A space with no global coordinates.

There are only nodes and the local rigid-motion frame-change carried by each
directed edge. The agent may consult an edge it stands on; it may never ask
'where am I' in absolute terms.

An edge's REVERSE comes in three modes, which is the whole of Tier-4 one-way-ness:
  reverse='inv'   reciprocal  (default; the reverse is the true inverse)   Tier 0-3
  reverse=None    strict one-way / trapdoor (no way back at all)           Tier 4
  reverse=<mat>   asymmetric  (a way back exists but is NOT the inverse)    Tier 4
edge_to returns None for an absent edge (never the identity) so the ruler can tell
'not traversable' from 'traversed to no effect'.
"""
from se2 import inv


class Space:
    def __init__(self):
        self.adj = {}                       # node -> list of (neighbor, T)

    def _store(self, a, b, T):
        self.adj.setdefault(a, []).append((b, T))
        self.adj.setdefault(b, [])          # ensure the target exists as a node

    def add(self, a, b, T, reverse='inv', bidir=None):
        if bidir is not None:               # back-compat: bidir=True->'inv', False->None
            reverse = 'inv' if bidir else None
        self._store(a, b, T)
        if reverse is None:
            return                          # strict one-way: no reverse edge
        if isinstance(reverse, str) and reverse == 'inv':
            self._store(b, a, inv(T))       # reciprocal
        else:
            self._store(b, a, reverse)      # asymmetric explicit reverse

    def edge_to(self, a, b):
        for (n, T) in self.adj.get(a, []):
            if n == b:
                return T
        return None                         # MUST be None, never identity

    def neighbors(self, a):
        return [n for (n, _) in self.adj.get(a, [])]

    def nodes(self):
        return list(self.adj.keys())
