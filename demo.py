"""Validate the ruler on known-answer spaces, Tiers 0 -> 4.

  py -3.12 demo.py

Every expected number was derived independently of the construction (and the
Tier-3/4 designs were adversarially verified before being written), so a sign or
convention bug cannot hide by matching a wrong expectation. If this all passes,
the ruler can be trusted on harder tiers on the way to Tier 6 (the Backrooms).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import numpy as np
from se2 import se2, Rz, Ry, inv, dev3, rot_of, orient
from space import Space
from builders import (flat_grid, cone, noncommute, noncommute_sameaxis,
                      noncommute_flattrans, COMM_LOOP, corridor, with_wormhole,
                      wormhole_cycle, is_wormhole_defect, flat_ring, tier4_oneway,
                      tier4_oneway_puretrans, tier4_trapdoor, cover, mobius, mobius_loop)
from ruler import (unreality, holonomy, walk, commutator_holonomy,
                   roundtrip_defect, oneway, betti1, forward_return_time,
                   forward_path)

_ALL = True


def chk(name, cond):
    global _ALL
    _ALL = _ALL and bool(cond)
    print(f"  [{'OK' if cond else 'XX'}] {name}")


def line(name, rot, tr, exp_rot, exp_tr):
    ok = abs(rot - exp_rot) < 1e-9 and abs(tr - exp_tr) < 1e-9
    chk(f"{name:<30s} rot={np.degrees(rot):8.3f}deg trans={tr:8.5f}  "
        f"(want {np.degrees(exp_rot):.3f}deg / {exp_tr:.3f})", ok)


def tier0():
    print("== TIER 0  flat grid — must read identity on every loop ==")
    g = flat_grid(4)
    loops = {
        "unit square": [(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)],
        "2x2 perimeter": [(0, 0), (1, 0), (2, 0), (2, 1), (2, 2),
                          (1, 2), (0, 2), (0, 1), (0, 0)],
        "non-convex L": [(0, 0), (1, 0), (2, 0), (2, 1), (1, 1),
                         (1, 2), (0, 2), (0, 1), (0, 0)],
    }
    for nm, lp in loops.items():
        r, t = unreality(g, lp)
        line(nm, r, t, 0.0, 0.0)


def tier2():
    print("\n== TIER 2  cone — hidden apex, planted angular defect ==")
    for d in (0.3, 0.6, 1.2):
        sp, apex, ring = cone(12, d)
        r, t = unreality(sp, ring)
        line(f"loop AROUND apex (def={d})", r, t, d, 0.0)
    sp, apex, ring = cone(12, 0.6)
    r, t = unreality(sp, [apex, ("R", 0), ("R", 1), apex])
    line("pie slice NOT winding apex", r, t, 0.0, 0.0)


def tier3():
    print("\n== TIER 3  non-commutativity (SE(3) yaw/pitch) — 'x then y' != 'y then x' ==")
    sp, A, B = noncommute(0.3, 0.4)
    C = commutator_holonomy(sp, *COMM_LOOP)            # = A B A^-1 B^-1
    rd, td = dev3(C)
    # INDEPENDENT expectation: analytic SO(3) product, computed without the builder
    Ca = Rz(0.3) @ Ry(0.4) @ Rz(-0.3) @ Ry(-0.4)
    exp = float(np.arccos(np.clip((np.trace(Ca) - 1) / 2, -1, 1)))
    chk(f"commutator rotdef {rd:.6f} == analytic {exp:.6f}", abs(rd - exp) < 1e-9)
    chk("transdef is a hard zero (pure rotation)", td < 1e-12)
    chk("small-angle a*b cross-check within 2%", abs(rd - 0.12) / 0.12 < 0.02)
    chk("ORDER matters: ||BA - AB|| > 0 (the real witness)",
        np.linalg.norm(B @ A - A @ B) > 1e-6)
    spc, _, _ = noncommute_sameaxis()
    chk("control same-axis -> commutes -> 0", dev3(commutator_holonomy(spc, *COMM_LOOP))[0] < 1e-12)
    spf, _, _ = noncommute_flattrans()
    chk("control flat-translations -> commute -> 0",
        max(dev3(commutator_holonomy(spf, *COMM_LOOP))) < 1e-12)


def tier4_wormhole():
    print("\n== TIER 4  wormhole — certificate = mouths' frames disagree (NOT b1) ==")
    r, t = unreality(with_wormhole(6, se2(0, 0, 0)), wormhole_cycle(6))
    chk(f"clean glue holonomy ({r:.3f},{t:.3f}) == (0,5)", abs(r) < 1e-9 and abs(t - 5) < 1e-9)
    chk("clean glue IS a defect", is_wormhole_defect(6, se2(0, 0, 0)) is True)
    chk("tuned glue is NOT a defect (negative control)",
        is_wormhole_defect(6, se2(0, -5, 0)) is False)
    r, t = unreality(with_wormhole(6, se2(0.7, 0, 0)), wormhole_cycle(6))
    chk(f"rotated glue rot defect {r:.3f} == 0.7", abs(r - 0.7) < 1e-9)
    chk("rotated glue IS a defect", is_wormhole_defect(6, se2(0.7, 0, 0)) is True)
    ring = flat_ring(6)
    chk("flat ring b1 == 1 (but...)", betti1(ring) == 1)
    chk("...flat ring loop CLOSES -> NOT a wormhole", max(unreality(ring, list(range(6)) + [0])) < 1e-9)
    chk("corridor (tree) b1 == 0", betti1(corridor(6)) == 0)


def tier4_oneway_test():
    print("\n== TIER 4  one-way passage — broken / asymmetric reciprocity ==")
    s = tier4_oneway()
    rot, tr = roundtrip_defect(s, "A", "B")
    chk(f"asym round-trip rot defect {rot:.3f} == 0.2 (gauge invariant)", abs(rot - 0.2) < 1e-9)
    chk(f"asym round-trip trans {tr:.5f} (fixed-frame regression)",
        abs(tr - 4.165068212757796) < 1e-9)
    chk("reciprocal control O-A -> (0,0)", max(roundtrip_defect(s, "O", "A")) < 1e-12)
    # gauge control: regauge node A -> rotation unchanged, translation moves
    gA = se2(0, 2.5, -1.7)
    sg = Space()
    sg.add("A", "B", inv(gA) @ se2(0.5, 3, -2), reverse=se2(-0.3, 1, 0) @ gA)
    rr, tt = roundtrip_defect(sg, "A", "B")
    chk("regauge A: rotation still 0.2", abs(rr - 0.2) < 1e-9)
    chk("regauge A: translation MOVED (4.165 is not invariant)",
        abs(tt - 4.165068212757796) > 1e-3)
    chk("pure-trans variant |t| == 2.7096 (a TRUE invariant)",
        abs(roundtrip_defect(tier4_oneway_puretrans(), "A", "B")[1] - 2.7095935320836637) < 1e-9)
    t = tier4_trapdoor()
    chk("trapdoor round-trip is None (undefined, NOT 0)", roundtrip_defect(t, "A", "B") is None)
    chk("trapdoor edge_to(B,A) is None", t.edge_to("B", "A") is None)
    chk("trapdoor oneway(A,B) is True", oneway(t, "A", "B") is True)
    chk("trapdoor control oneway(O,A) is False", oneway(t, "O", "A") is False)
    chk("trapdoor walk back ['B','A','O'] is None", walk(t, ["B", "A", "O"]) is None)


def tier4_cover():
    print("\n== TIER 4  cyclic n-fold cover — wind n times to return (topological) ==")
    for n in (1, 2, 3, 5):
        sp = cover(n, 6)
        chk(f"n={n}: forward_return_time (read from graph) == n",
            forward_return_time(sp, (0, 0), 6) == n)
        big = forward_path(sp, (0, 0), 6, n)
        chk(f"n={n}: forward orbit is a single {n*6}-cycle", len(set(big[:-1])) == n * 6)
        chk(f"n={n}: flat holonomy is identity (metric ruler blind to n)",
            max(unreality(sp, big)) < 1e-9)
    chk("n=3 winding-sign witness: one circuit -> sheet 1",
        forward_path(cover(3, 6), (0, 0), 6, 1)[-1] == (1, 0))
    n, delta = 5, 0.8
    spv = cover(n, 6, delta=delta)
    big = forward_path(spv, (0, 0), 6, n)
    exp = float(np.arctan2(np.sin(n * delta), np.cos(n * delta)))   # folded n*delta
    chk(f"Variant B: rot {rot_of(holonomy(spv, big)):.4f} == folded n*delta {exp:.4f}",
        abs(rot_of(holonomy(spv, big)) - exp) < 1e-9)


def tier5():
    print("\n== TIER 5  non-orientable (Mobius) — the coordinate SYSTEM fails ==")
    sp = mobius(6)
    H = holonomy(sp, mobius_loop(6))
    chk("Mobius loop holonomy is orientation-REVERSING (det = -1)",
        abs(orient(H) - (-1)) < 1e-9)
    # control: a plain flat ring keeps orientation (det = +1)
    chk("flat ring keeps orientation (det = +1)",
        abs(orient(holonomy(flat_ring(6), list(range(6)) + [0])) - 1) < 1e-9)


def main():
    tier0()
    tier2()
    tier3()
    tier4_wormhole()
    tier4_oneway_test()
    tier4_cover()
    tier5()
    print("\nRESULT:",
          "ALL PASS — ruler trustworthy through Tier 5." if _ALL
          else "FAILURES present — fix before climbing further.")


if __name__ == "__main__":
    main()
