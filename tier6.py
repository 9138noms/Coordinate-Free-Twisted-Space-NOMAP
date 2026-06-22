"""Tier 6 — consistency collapse (the Backrooms). The unreality becomes a STATISTIC.

Tiers 0-5 fix the connection, so a loop's holonomy is a REPEATABLE value (measure
twice, get the same number). Tier 6 lets the connection vary, so repeating a loop
K times is NOT repeatable: it scatters, or drifts, or depends on what you measured
before, or is over-determined with no consistent value at all. The SHAPE of that
non-repeatability — the gluing-failure pattern — is the new measurement, and it
resolves into four distinguishable collapse-modes:

  CONTRADICTORY     static, over-determined : irreducible residual R*>0 (rot OR trans)
  NONDETERMINISTIC  ctx.rng                  : i.i.d. scatter, var>0, no trend, no memory
  TIME-VARYING      ctx.clock                : deterministic drift, R^2->1, held-clock FLAT
  OBSERVER-COUPLED  ctx.visit                : deterministic ramp, held-clock still CLIMBS

Each carries the verifier-mandated corrections: variance tolerance scales with the
variance estimated (factor j), np.unwrap before every statistic, ddof=1, BOTH
rotation and translation channels for contradiction, and the held-clock re-measure
(not a fragile single other-edge crossing) to separate observer from time-drift.

  py -3.12 tier6.py   -> self-validating demo of all four collapse-modes + control
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
from se2 import se2
from space import Space
from ruler import (repeat_holonomy, held_clock_remeasure, holo_series_clock,
                   frame_fit_residual)
from builders import (build_nondet, drifting_space, build_observer,
                      build_contradiction, build_contradiction_trans, stable_cone3)


def _line_fit(y):
    idx = np.arange(len(y))
    A = np.vstack([idx, np.ones(len(y))]).T
    slope, intc = np.linalg.lstsq(A, y, rcond=None)[0]
    resid = y - (slope * idx + intc)
    return float(slope), float(intc), resid


def tier6_features(space, loop, K=4000, hold_K=200):
    """Repeat-measure the loop and reduce to the discriminating feature vector.
    Discriminator order is load-bearing (see classify_tier6)."""
    rot_res, trans_res, _ = frame_fit_residual(space)            # static over-determination

    raw = repeat_holonomy(space, loop, K)
    s = np.unwrap(raw[~np.isnan(raw)])                           # survive the +/-pi branch cut
    mean, var = float(s.mean()), float(s.var(ddof=1))            # ddof=1 -> E[var]=sigma^2
    slope, _, resid = _line_fit(s)
    rmse = float(np.sqrt((resid ** 2).mean()))
    R2 = float(1 - resid.var() / var) if var > 0 else 0.0
    r = resid - resid.mean()
    ac1 = float(np.corrcoef(r[:-1], r[1:])[0, 1]) if len(r) > 2 and r.std() > 1e-15 else 0.0

    # observer vs time-drift: re-measure with the CLOCK HELD. A clock-driven edge goes
    # flat; an observer edge keeps climbing (its visit count still advances).
    hraw = held_clock_remeasure(space, loop, hold_K)
    hs = np.unwrap(hraw[~np.isnan(hraw)])
    held_slope = _line_fit(hs)[0] if len(hs) > 2 else 0.0

    return dict(rot_res=rot_res, trans_res=trans_res, mean=mean, var=var,
                slope=slope, rmse=rmse, R2=R2, ac1=ac1, held_slope=float(held_slope))


def classify_tier6(f, eps=1e-9, eps_var=1e-12, eps_slope=1e-3,
                   R2_cut=0.5, ac1_cut=0.3, held_cut=1e-3):
    if f['rot_res'] > eps or f['trans_res'] > eps:              # (i) static over-determination
        return "CONTRADICTORY"
    if f['var'] < eps_var and abs(f['slope']) < eps_slope:      # null: a fixed Tier 0-5 space
        return "STABLE"
    if f['R2'] > R2_cut and abs(f['slope']) > eps_slope and f['rmse'] < 1e-6:
        # deterministic ramp = (iv) time-drift OR (ii) observer
        return "OBSERVER-COUPLED" if abs(f['held_slope']) > held_cut else "TIME-VARYING"
    if abs(f['R2']) < R2_cut and abs(f['ac1']) < ac1_cut:       # (iii) i.i.d. scatter
        return "NONDETERMINISTIC"
    return "UNRESOLVED"                                         # weak effect below thresholds


def _nondet_chain(j, mu, sigma, seed):
    """j noisy rotation edges in series, closed by a rot-0 edge. Holonomy rotation =
    sum of j i.i.d. N(mu,sigma) -> mean j*mu, var j*sigma^2 (the scaling law)."""
    sp = Space(seed)
    for i in range(j):
        sp.add(f"N{i}", f"N{i+1}", lambda c: se2(c.rng.normal(mu, sigma), 0, 0), reverse=None)
    sp.add(f"N{j}", "N0", se2(0, 0, 0), reverse=None)
    return sp, [f"N{i}" for i in range(j + 1)] + ["N0"]


def demo():
    K, seed = 4000, 777
    ok = True

    def chk(name, cond):
        nonlocal ok
        ok = ok and bool(cond)
        print(f"  [{'OK' if cond else 'XX'}] {name}")

    print("== TIER 6  consistency collapse — the unreality is now a STATISTIC ==")

    # (iii) NON-DETERMINISTIC: var = j*sigma^2, mean = j*mu, classify
    print("-- (iii) non-deterministic (same door, somewhere different each time)")
    for j in (1, 3):
        mu, sigma = 0.3, 0.05
        sp, loop = _nondet_chain(j, mu, sigma, seed)
        s = np.unwrap(repeat_holonomy(sp, loop, K))
        chk(f"j={j}: mean {s.mean():.4f} == {j*mu} (5-sigma)",
            abs(s.mean() - j * mu) < 5 * sigma * np.sqrt(j / K))
        chk(f"j={j}: var {s.var(ddof=1):.5f} == {j*sigma**2:.5f} (corrected xj tol)",
            abs(s.var(ddof=1) - j * sigma ** 2) < 5 * (j * sigma ** 2) * np.sqrt(2 / K))
    sp, loop = build_nondet(0.3, 0.05, seed)
    chk("classify -> NONDETERMINISTIC", classify_tier6(tier6_features(sp, loop, K)) == "NONDETERMINISTIC")
    sp_a, loop_a = build_nondet(0.3, 0.05, seed)          # same seed -> bitwise reproducible
    sp_b, loop_b = build_nondet(0.3, 0.05, seed)
    chk("reproducible under fixed seed",
        np.allclose(repeat_holonomy(sp_a, loop_a, 50), repeat_holonomy(sp_b, loop_b, 50)))

    # (iv) TIME-VARYING: drift law theta0 + c*t, classify, held-clock FLAT
    print("-- (iv) time-varying (the space rewires itself as the clock advances)")
    sp, loop = drifting_space(0.3, 0.05)
    chk("classify -> TIME-VARYING", classify_tier6(tier6_features(sp, loop, 300)) == "TIME-VARYING")
    spd, loopd = drifting_space(0.3, 0.05)
    law = np.unwrap(holo_series_clock(spd, loopd, 50))
    slope, intc, _ = _line_fit(law)
    chk(f"drift law slope {slope:.4f} == c=0.05", abs(slope - 0.05) < 1e-9)
    chk(f"drift law intercept {intc:.4f} == theta0=0.3", abs(intc - 0.3) < 1e-9)

    # (ii) OBSERVER-COUPLED: back-action delta, held-clock still CLIMBS
    print("-- (ii) observer-coupled (measuring the space changes it)")
    sp, loop = build_observer(0.05)
    f = tier6_features(sp, loop, 300)
    chk("classify -> OBSERVER-COUPLED", classify_tier6(f) == "OBSERVER-COUPLED")
    chk(f"held-clock re-measure still climbs (slope {f['held_slope']:.4f} ~ delta=0.05)",
        abs(f['held_slope'] - 0.05) < 1e-6)

    # (i) CONTRADICTORY: irreducible residual, BOTH channels
    print("-- (i) contradictory (no consistent frame, even at one instant)")
    rr, tr, _ = frame_fit_residual(build_contradiction(0.30, 0.50)[0])
    chk(f"rotation contradiction R* {rr:.4f} == (0.2)^2/2 = 0.02", abs(rr - 0.02) < 1e-9)
    rr2, tr2, _ = frame_fit_residual(build_contradiction_trans((1, 0), (1, 5))[0])
    chk(f"translation contradiction trans_res {tr2:.4f} == 12.5 (rot-only would MISS)",
        abs(tr2 - 12.5) < 1e-9 and rr2 < 1e-12)
    spc, loopc = build_contradiction(0.30, 0.50)
    chk("classify -> CONTRADICTORY", classify_tier6(tier6_features(spc, loopc, 200)) == "CONTRADICTORY")

    # CONTROL: a fixed Tier-2 cone read the SAME way must be STABLE (no false fire)
    print("-- control: a fixed defect must read STABLE (var ~ 0)")
    sp, loop = stable_cone3(0.7)
    fc = tier6_features(sp, loop, K)
    chk(f"fixed cone var {fc['var']:.2e} ~ 0 -> STABLE", classify_tier6(fc) == "STABLE")

    print("\nRESULT:",
          "ALL PASS — the four collapse-modes are distinguishable; the detector never "
          "fires on a fixed defect." if ok else "FAILURES present.")


if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    demo()
