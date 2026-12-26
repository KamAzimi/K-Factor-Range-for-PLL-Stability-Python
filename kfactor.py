#!/usr/bin/env python3
"""Range of the K-factor that keeps a grid-following plant synchronized.

For every fault in a study, this module finds the values of K for which the
phase-locked loop (PLL) of an inverter-based plant has a stable equilibrium
while the fault is on. It then combines the ranges of all faults and
recommends one setting. The calculation is algebraic: it solves the sequence
circuits and needs neither a time-domain simulation nor the PLL's parameters.

It describes a generic plant that
  * gives priority to reactive current, following
    |IQ| = offset + K * (pre-fault voltage - voltage) at the inverter terminal,
  * uses the rest of its current limit for active current, and
  * injects negative-sequence reactive current in unbalanced faults.

Use it from the command line:
    python kfactor.py plant_240MVA.json

or from Python:
    import json, kfactor
    case = json.load(open("plant_240MVA.json"))
    result = kfactor.solve_case(case)
    print(result["common_range"], result["selected_k"])

Only NumPy is required. Every input is described in README.md.
"""

import argparse
import csv
import json
import math
import sys
from functools import lru_cache

import numpy as np

__version__ = "1.0.0"

FAULT_TYPES = ("ABCG", "AG", "BC", "BCG")
FAULT_NAMES = {
    "ABCG": "Three-phase",
    "AG": "Line-to-ground",
    "BC": "Line-to-line",
    "BCG": "Double-line-to-ground",
}
PHASES = (0.0, -2 * math.pi / 3, 2 * math.pi / 3)
TINY = 1e-9
K_AT_LIMIT = 1e4  # stands for "every larger K": reactive current is saturated


class CaseError(ValueError):
    """An input is missing or has a value the method cannot use."""


# --------------------------------------------------------------------------
# 1. Inputs
# --------------------------------------------------------------------------

def _number(block, key, where, low=None, high=None, above=None):
    try:
        value = float(block[key])
    except KeyError:
        raise CaseError(f"{where}: '{key}' is missing.") from None
    except (TypeError, ValueError):
        raise CaseError(f"{where}: '{key}' must be a number.") from None
    if not math.isfinite(value):
        raise CaseError(f"{where}: '{key}' must be a finite number.")
    if low is not None and value < low:
        raise CaseError(f"{where}: '{key}' must be at least {low}.")
    if high is not None and value > high:
        raise CaseError(f"{where}: '{key}' must be at most {high}.")
    if above is not None and value <= above:
        raise CaseError(f"{where}: '{key}' must be greater than {above}.")
    return value


def _impedance(block, name, where):
    return complex(_number(block, "r" + name, where, low=0),
                   _number(block, "x" + name, where, low=0))


def _optional(block, key, where):
    return None if block.get(key) in (None, "") else _number(block, key, where, low=0)


def plant_impedance(case):
    """Impedance between inverter terminal and point of measurement.

    Returns (positive/negative sequence, zero sequence), in pu on S_base.
    """
    plant = case["plant"]
    if plant.get("zeq_mode", "components") == "total":
        return _impedance(plant, "eq1", "Plant"), _impedance(plant, "eq0", "Plant")
    # Transformer reactances are given on the transformers' own ratings.
    n = _number(plant, "n", "Plant", low=1)
    sbase = _number(case["system"], "sbase", "System", above=0)
    xt1 = _number(plant, "xt1", "Plant", low=0) * sbase / _number(plant, "su", "Plant", above=0)
    xt2 = _number(plant, "xt2", "Plant", low=0) * sbase / _number(plant, "st2", "Plant", above=0)
    z = complex(
        _number(plant, "rclc", "Plant", low=0),
        xt1 / n + _number(plant, "xclc", "Plant", low=0) + xt2)
    return z, complex(0, xt2)


def short_circuit_ratio(case, grid):
    s_plant = float(case["plant"]["n"]) * float(case["plant"]["su"])
    z = _impedance(grid, "1", "Grid") + _impedance(case["line"], "1", "Tie-line")
    return round(float(case["system"]["sbase"]) / (s_plant * abs(z)), 5) if abs(z) else None


def estimate_prefault_voltage(case, grid, op):
    """Terminal voltage before the fault, from a two-bus load flow.

    P and Q are the plant's output at the inverter terminal, in pu of the
    plant rating. Returns None when the dispatch has no load-flow solution.
    """
    scale = float(case["plant"]["n"]) * float(case["plant"]["su"]) / float(case["system"]["sbase"])
    p, q = float(op["p"]) * scale, float(op["q"]) * scale
    z = (plant_impedance(case)[0] + _impedance(case["line"], "1", "Tie-line")
         + _impedance(grid, "1", "Grid"))
    # |V|^4 - (2(RP + XQ) + Vth^2)|V|^2 + |Z|^2 |S|^2 = 0, upper solution
    b = 2 * (z.real * p + z.imag * q) + float(grid["vth"]) ** 2
    disc = b * b - 4 * abs(z) ** 2 * (p * p + q * q)
    return None if disc < 0 or b <= 0 else math.sqrt((b + math.sqrt(disc)) / 2)


def prefault_voltage(case, grid, op):
    if op.get("vpre_mode", "estimate") == "enter":
        return _number(op, "vpre", f"Operating point '{op.get('name', '')}'", above=0)
    v = estimate_prefault_voltage(case, grid, op)
    if v is None:
        raise CaseError(
            f"Operating point '{op.get('name', '')}' cannot be delivered to grid "
            f"'{grid.get('name', '')}': the load flow has no solution. Lower P, "
            "strengthen the grid, or enter the pre-fault voltage.")
    return v


def k_grid(case):
    """Values of K to test: from 0 to the search limit in fixed steps."""
    s, c = case["settings"], case["control"]
    step = _number(s, "k_step", "Settings", low=0.01, high=0.5)
    top = _number(s, "k_search_max", "Settings", low=1, high=20)
    for other in (c.get("kgc_max"), c.get("kset_max")):
        if other not in (None, ""):
            top = max(top, min(float(other), 20.0))
    return tuple(round(i * step, 6) for i in range(int(round(top / step)) + 1))


# --------------------------------------------------------------------------
# 2. Fault circuits
# --------------------------------------------------------------------------

def _parallel(a, b):
    return a * b / (a + b) if a + b else 0j


def fault_coefficients(ftype, m, rf, z_left, z_right):
    """Coefficients of the terminal voltage during a fault.

    V1 = a1*Vth + a2*I1 + a3*I2      positive sequence
    V2 = b1*Vth + b2*I1 + b3*I2      negative sequence

    I1 and I2 are the plant's sequence currents. z_left and z_right hold the
    (zero, positive, negative) impedances on each side of the fault. Phase A
    is the reference, so the faulted phases are AG, BC and BCG. The generic
    plant treats the phases alike, so other phases give the same range.
    """
    zl0, zl1, zl2 = z_left
    z0, z1, z2 = _parallel(zl0, z_right[0]), z_right[1], z_right[2]
    if ftype == "ABCG":
        return rf / (rf + z1), zl1 + _parallel(z1, rf), 0j, 0j, 0j, 0j
    if ftype in ("AG", "BC"):
        loop = z1 + z2 + (z0 + 3 * rf if ftype == "AG" else rf)
        sign = -1 if ftype == "AG" else 1
        cross = sign * z1 * z2 / loop
        return (1 - z1 / loop, zl1 + z1 - z1 * z1 / loop, cross,
                sign * z2 / loop, cross, zl2 + z2 - z2 * z2 / loop)
    if ftype == "BCG":
        ground = 3 * rf + z0
        # The three networks meet at one node; written without divisions by a
        # single impedance so that a zero impedance is allowed.
        den = z2 * ground + z1 * ground + z1 * z2
        y = z1 * z2 * ground / den
        a1 = z2 * ground / den
        return a1, zl1 + y, y, a1, y, zl2 + y
    raise CaseError(f"Unknown fault type '{ftype}'. Use one of {', '.join(FAULT_TYPES)}.")


# --------------------------------------------------------------------------
# 3. Range of K for one fault
# --------------------------------------------------------------------------
# Each solver returns, for every K (plus one last entry for a saturated
# reactive current): admissible?, and the equilibrium the plant would hold.

def _empty(count):
    return {"ok": np.zeros(count, bool),
            **{key: np.full(count, np.nan)
               for key in ("slack", "v", "ip", "iq", "i2", "limited")}}


def solve_balanced(ks, coeff, vth, scale, imax, vpre, offset, slack_min):
    """Three-phase fault: closed form, swept along the current angle.

    Every point of the sweep is a possible split of the current limit between
    active and reactive current. If the plant can hold that split, the
    voltage follows, and so does the one K that would have asked for it.
    """
    a1, a2 = coeff[:2]
    v_sync = vth * abs(a1)
    iq = imax * np.sin(np.linspace(math.asin(min(offset / imax, 1.0)), math.pi / 2, 12001))
    ip = np.sqrt(np.maximum(imax ** 2 - iq ** 2, 0))
    drive = scale * (ip - 1j * iq) * a2
    use = np.abs(drive.imag) / v_sync           # share of v_sync that is used
    holds = use <= 1
    v = drive.real + v_sync * np.sqrt(np.maximum(1 - use ** 2, 0))
    drop = vpre - v
    holds &= v > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        k_of = np.where(drop > TINY, (iq - offset) / drop, np.inf)
    slack = v_sync * (1 - use)

    out = _empty(len(ks) + 1)

    def keep(i, j, limited):
        if not out["ok"][i] or v[j] > out["v"][i]:
            out["ok"][i] = True
            for key, val in (("slack", slack[j]), ("v", v[j]), ("ip", ip[j]),
                             ("iq", iq[j]), ("i2", 0.0), ("limited", float(limited))):
                out[key][i] = val

    valid = holds & (drop > TINY)
    pair = valid[:-1] & valid[1:]
    for i, k in enumerate(ks):
        for j in np.flatnonzero(pair & ((k_of[:-1] - k) * (k_of[1:] - k) <= 0)):
            keep(i, j if abs(k_of[j] - k) <= abs(k_of[j + 1] - k) else j + 1, False)
        if holds[0] and drop[0] <= TINY:        # no voltage drop, K has no effect
            keep(i, 0, False)
    if holds[0] and drop[0] <= TINY:
        keep(len(ks), 0, False)
    # Reactive current at the limit: the same point for every larger K.
    if holds[-1] and use[-1] <= 1 - slack_min and drop[-1] > TINY:
        for i, k in enumerate(list(ks) + [K_AT_LIMIT]):
            if k >= k_of[-1]:
                keep(i, -1, True)
    return out


def _allocate(v1, v2, k, ratio, imax, vpre, offset, angle2):
    """Split the current limit between the sequences, reactive current first.

    Returns active and reactive positive-sequence current, the size of the
    negative-sequence current, and whether the reactive part was scaled down.
    """
    beta = math.pi + np.angle(v2) - np.angle(v1) + (angle2 - math.pi / 2)
    want1 = k * np.maximum(vpre - np.abs(v1), 0)
    want2 = ratio * k * np.abs(v2)
    # Largest rho in [0, 1] that keeps each phase within the limit when the
    # active current is zero: one quadratic per phase.
    rho = np.ones_like(want1)
    cosines = [np.cos(beta + p) for p in PHASES]
    sines = [np.sin(beta + p) for p in PHASES]
    a_floor = 1e-30
    for c in cosines:
        a = want1 ** 2 + want2 ** 2 + 2 * want1 * want2 * c
        b = offset * (want1 + want2 * c)
        root = (-b + np.sqrt(np.maximum(b * b + a * (imax ** 2 - offset ** 2), 0))) / np.maximum(a, a_floor)
        rho = np.where(a > a_floor, np.minimum(rho, root), rho)
    limited = rho < 1
    iq, i2 = offset + rho * want1, rho * want2
    # Largest active current that keeps each phase within the limit.
    ip = np.full_like(iq, np.inf)
    for c, s in zip(cosines, sines):
        ip = np.minimum(ip, np.sqrt(np.maximum(imax ** 2 - (iq + i2 * c) ** 2, 0)) - i2 * s)
    return np.maximum(ip, 0), iq, i2, limited


def solve_unbalanced(ks, coeff, vth, scale, imax, vpre, offset, ratio, angle2,
                     slack_min, angle_step):
    """Unbalanced fault: sequence circuits solved at each K and PLL angle.

    The plant's currents depend on the voltages and the voltages depend on
    the currents, so each point is iterated until the two agree. An
    equilibrium is a PLL angle where the q-axis voltage crosses zero. Only
    angles between -90 and 90 degrees are scanned, measured between the grid's
    contribution and the PLL's d axis: an equilibrium outside is unstable.
    """
    a1, a2, a3, b1, b2, b3 = coeff
    k_all = np.array(list(ks) + [K_AT_LIMIT])
    count = int(round(180 / angle_step)) + 1
    theta = np.linspace(-math.pi / 2, math.pi / 2, count)
    source = vth * np.exp(1j * (theta - np.angle(a1)))
    shape = (len(k_all), count)
    kk = np.repeat(k_all, count)
    e1, e2 = np.tile(a1 * source, len(k_all)), np.tile(b1 * source, len(k_all))

    def voltages(v1, v2, idx):
        ip, iq, i2, limited = _allocate(v1, v2, kk[idx], ratio, imax, vpre, offset, angle2)
        c1 = scale * (ip - 1j * iq)
        c2 = scale * i2 * np.exp(1j * angle2) * v2 / np.maximum(np.abs(v2), TINY)
        return (e1[idx] + a2 * c1 + a3 * c2, e2[idx] + b2 * c1 + b3 * c2,
                ip, iq, i2, limited)

    v1, v2 = e1.copy(), e2.copy()
    done = np.zeros(kk.size, bool)

    def settle(points, damping):
        """Iterate the given points until voltages and currents agree."""
        for w in damping:
            if points.size == 0:
                break
            n1, n2, *_ = voltages(v1[points], v2[points], points)
            change = np.maximum(np.abs(n1 - v1[points]), np.abs(n2 - v2[points]))
            v1[points] += w * (n1 - v1[points])
            v2[points] += w * (n2 - v2[points])
            done[points[change < 2e-6]] = True
            points = points[change >= 2e-6]

    # Damped iteration; the step shrinks for the points that keep oscillating.
    settle(np.arange(kk.size), [0.6] * 25 + [0.3] * 55 + [0.12] * 160)
    # A few points close to a crossing may still oscillate: smaller steps.
    v_now = voltages(v1, v2, np.arange(kk.size))[0].reshape(shape)
    near = np.zeros((shape[0], count + 6), bool)
    flips = v_now.imag[:, :-1] * v_now.imag[:, 1:] <= 0
    for shift in range(7):
        near[:, shift:shift + count - 1] |= flips
    near = near[:, 3:-3]
    settle(np.flatnonzero(near.ravel() & ~done), [0.05] * 300 + [0.015] * 900)
    v1, v2, ip, iq, i2, limited = voltages(v1, v2, np.arange(kk.size))

    vd, vq = v1.real.reshape(shape), v1.imag.reshape(shape)
    done = done.reshape(shape)
    ip, iq, i2, limited = (x.reshape(shape) for x in (ip, iq, i2, limited))
    v_sync = vth * abs(a1)
    out = _empty(len(k_all))
    crossing = (vq[:, :-1] * vq[:, 1:] <= 0) & done[:, :-1] & done[:, 1:] & (vd[:, :-1] > 0)
    for i, j in zip(*np.nonzero(crossing)):
        span = vq[i, j] - vq[i, j + 1]
        t = vq[i, j] / span if span else 0.0
        slack = v_sync * (1 - abs(math.sin(theta[j] + t * (theta[j + 1] - theta[j]))))
        is_limited = bool(limited[i, j] and limited[i, j + 1])
        if is_limited and slack < slack_min * v_sync:
            continue
        volt = vd[i, j] + t * (vd[i, j + 1] - vd[i, j])
        if out["ok"][i] and volt <= out["v"][i]:
            continue
        out["ok"][i] = True
        out["v"][i], out["slack"][i], out["limited"][i] = volt, slack, float(is_limited)
        for key, arr in (("ip", ip), ("iq", iq), ("i2", i2)):
            out[key][i] = arr[i, j] + t * (arr[i, j + 1] - arr[i, j])
    # K values whose only candidate angle did not settle: reported, not guessed.
    doubt = (vq[:, :-1] * vq[:, 1:] <= 0) & ~(done[:, :-1] & done[:, 1:]) & (vd[:, :-1] > 0)
    out["unsettled"] = int((doubt.any(axis=1) & ~out["ok"])[:-1].sum())
    return out


@lru_cache(maxsize=4096)
def _solve_cached(ftype, ks, coeff, vth, scale, imax, vpre, offset, ratio, angle2,
                  slack_min, angle_step):
    if ftype == "ABCG":
        return solve_balanced(ks, coeff, vth, scale, imax, vpre, offset, slack_min)
    return solve_unbalanced(ks, coeff, vth, scale, imax, vpre, offset, ratio, angle2,
                            slack_min, angle_step)


def _clean(values, digits=5):
    return [None if not math.isfinite(x) else round(float(x), digits) for x in values]


def solve_fault(case, fault, grid, op):
    """Range of K for one fault, on one grid, from one operating point."""
    ftype = fault["type"]
    if ftype not in FAULT_TYPES:
        raise CaseError(f"Unknown fault type '{ftype}'. Use one of {', '.join(FAULT_TYPES)}.")
    system, plant, control, settings = (case[s] for s in ("system", "plant", "control", "settings"))
    m = _number(fault, "m", "Fault", low=0, high=1)
    rf_ohm = _number(fault, "rf", "Fault", above=0)
    sbase = _number(system, "sbase", "System", above=0)
    vbase = _number(system, "vbase", "System", above=0)
    n = _number(plant, "n", "Plant", low=1)
    su = _number(plant, "su", "Plant", above=0)
    imax = _number(plant, "imax", "Plant", above=0)
    vth = _number(grid, "vth", "Grid", above=0)
    offset = _number(op, "iq_offset", "Operating point", low=0)
    if offset >= imax:
        raise CaseError("Operating point: the reactive-current offset must be below the current limit.")
    ratio = _number(control, "k_ratio", "Control", low=0, high=5)
    angle2 = math.radians(_number(control, "angle_neg", "Control", low=90, high=100))
    slack_min = _number(settings, "slack_min", "Settings", low=0, high=0.9)
    angle_step = _number(settings, "angle_step", "Settings", low=0.1, high=5)
    vpre = prefault_voltage(case, grid, op)

    zeq, zeq0 = plant_impedance(case)
    line = {s: _impedance(case["line"], s, "Tie-line") for s in "012"}
    thev = {s: _impedance(grid, s, "Grid") for s in "012"}
    left = (zeq0 + m * line["0"], zeq + m * line["1"], zeq + m * line["2"])
    right = tuple(thev[s] + (1 - m) * line[s] for s in "012")
    coeff = fault_coefficients(ftype, m, rf_ohm * sbase / vbase ** 2, left, right)

    ks = k_grid(case)
    out = _solve_cached(ftype, ks, coeff, vth, n * su / sbase, imax, vpre, offset,
                        ratio, angle2, slack_min, angle_step)
    ok = out["ok"]
    hits = np.flatnonzero(ok[:-1])
    # Once the reactive current is limited, a larger K changes nothing, so an
    # equilibrium that is limited at the largest tested K holds for every K above.
    unbounded = bool(ok[-2] and (ok[-1] or out["limited"][-2] == 1))
    to_limit = bool(ok[-2] and not unbounded)   # admissible up to the search limit
    result = {
        "k": list(ks),
        "ok": [bool(x) for x in ok[:-1]],
        "k_min": ks[hits[0]] if hits.size else None,
        "k_max": None if ok[-2] or not hits.size else ks[hits[-1]],
        "unbounded": unbounded,
        "to_limit": to_limit,
        "empty": not hits.size,
        "gap": bool(hits.size and hits.size != hits[-1] - hits[0] + 1),
        "v_sync": round(vth * abs(coeff[0]), 5),
        "vpre": round(vpre, 4),
        "scr": short_circuit_ratio(case, grid),
        "unsettled": out.get("unsettled", 0),
    }
    for key in ("slack", "v", "ip", "iq", "i2"):
        result[key] = _clean(out[key][:-1])
    result["limited"] = [bool(x == 1) for x in out["limited"][:-1]]
    return result


# --------------------------------------------------------------------------
# 4. One setting for all faults
# --------------------------------------------------------------------------

def list_scenarios(case):
    """Every enabled fault, on every grid condition, at every operating point."""
    faults = [f for f in case["faults"] if f.get("on", True)]
    return [{"fault": f, "grid": g, "op": o}
            for g in case["grids"] for o in case["operating_points"] for f in faults]


def label(scenario, case):
    f = scenario["fault"]
    text = f"{f['type']}, m = {float(f['m']):g}, Rf = {float(f['rf']):g} ohm"
    if len(case["grids"]) > 1:
        text += f", {scenario['grid'].get('name', 'grid')}"
    if len(case["operating_points"]) > 1:
        text += f", {scenario['op'].get('name', 'operating point')}"
    return text


def combine(case, results):
    """Common range of K, recommended setting, and the checks around it."""
    control, settings = case["control"], case["settings"]
    eps_l = _number(settings, "eps_l", "Settings", low=0, high=1)
    eps_u = _number(settings, "eps_u", "Settings", low=0, high=1)
    kset_min = _optional(control, "kset_min", "Control") or 0.0
    kset_max = _optional(control, "kset_max", "Control")
    kgc_min = _optional(control, "kgc_min", "Control")
    kgc_max = _optional(control, "kgc_max", "Control")
    for low, high, what in ((kset_min, kset_max, "settable range"), (kgc_min, kgc_max, "grid-code range")):
        if low is not None and high is not None and low > high:
            raise CaseError(f"Control: the {what} has a lower end above its upper end.")

    ks = np.array(k_grid(case))
    tol = 1e-6
    settable = (ks >= kset_min - tol) & (ks <= (kset_max if kset_max is not None else np.inf) + tol)
    empty = [i for i, r in enumerate(results) if r["empty"]]
    live = [i for i, r in enumerate(results) if not r["empty"]]
    inside = np.array([r["ok"] for r in results], bool).reshape(len(results), len(ks))
    guarded = inside.copy()
    for i in live:
        r = results[i]
        if r["k_min"] > 0:
            guarded[i] &= ks >= r["k_min"] + eps_l - tol
        if r["k_max"] is not None:
            guarded[i] &= ks <= r["k_max"] - eps_u + tol

    summary = {"count": len(results), "empty": empty, "common_range": None,
               "selected_k": None, "rule": None, "not_covered": [], "notes": []}
    if not live:
        summary["notes"].append("No fault in the study has a K that keeps an equilibrium.")
        summary["not_covered"] = empty
        summary["coverage"] = [0] * len(ks)
        return summary

    common = inside[live].all(axis=0)
    in_set = common & settable
    # A common range counts as open when every fault's range is open.
    open_top = all(results[i]["k_max"] is None for i in live) and kset_max is None
    if in_set.any():
        hits = ks[in_set]
        summary["common_range"] = {"min": float(hits[0]), "max": None if open_top else float(hits[-1])}

    safe = guarded[live].all(axis=0) & settable
    if safe.any():
        summary["rule"] = "all"
        slack = np.array([[np.nan if x is None else x for x in results[i]["slack"]] for i in live])
        worst = np.full(len(ks), -np.inf)
        worst[safe] = slack[:, safe].min(axis=0)
        pick = int(np.flatnonzero(worst >= worst.max() - 1e-3)[0])
    else:
        summary["rule"] = "most"
        votes = np.where(settable, guarded.sum(axis=0), -1)
        if votes.max() <= 0:
            summary["notes"].append("No settable K lies inside any fault's range.")
            pick = None
        else:
            pick = int(np.flatnonzero(votes == votes.max())[0])
    summary["coverage"] = [int(x) for x in inside.sum(axis=0)]

    if pick is None:
        summary["not_covered"] = list(range(len(results)))
        return summary
    k = float(ks[pick])
    summary["selected_k"] = k
    summary["not_covered"] = [i for i in range(len(results)) if not inside[i, pick]]
    in_margin = [i for i in live if inside[i, pick] and not guarded[i, pick]]
    summary["within_margin"] = in_margin

    if (kgc_min is not None and k < kgc_min - tol) or (kgc_max is not None and k > kgc_max + tol):
        summary["notes"].append("The recommended K is outside the grid-code range.")
    unsettled = sum(1 for r in results if r["unsettled"])
    if unsettled:
        summary["notes"].append(f"{unsettled} fault(s) have a K where the iteration did not settle; "
                                "that K is counted as not admissible.")
    if kset_max is not None or kset_min > 0:
        blocked = [i for i in live if not (inside[i] & settable).any()]
        if blocked:
            summary["notes"].append(f"{len(blocked)} fault(s) have a range with no settable K.")

    # Faults worth confirming in a time-domain simulation at this K.
    kinds = [s["fault"]["type"] for s in list_scenarios(case)]
    confirm = {i for i, kind in enumerate(kinds) if kind == "ABCG"} | set(summary["not_covered"])
    unbalanced = [(results[i]["slack"][pick], i) for i, kind in enumerate(kinds)
                  if kind != "ABCG" and results[i]["slack"][pick] is not None]
    if unbalanced:
        confirm.add(min(unbalanced)[1])
    summary["confirm"] = sorted(confirm)
    rated = [(results[i]["slack"][pick], i) for i in live if results[i]["slack"][pick] is not None]
    summary["critical"] = min(rated)[1] if rated else None
    return summary


def solve_case(case):
    """Solve every fault of a case and combine the ranges."""
    scenarios = list_scenarios(case)
    if not scenarios:
        raise CaseError("Switch on at least one fault.")
    results = [solve_fault(case, s["fault"], s["grid"], s["op"]) for s in scenarios]
    return {**combine(case, results), "faults": results,
            "labels": [label(s, case) for s in scenarios]}


# --------------------------------------------------------------------------
# 5. Sweeps
# --------------------------------------------------------------------------

SWEEPS = {
    "m": "Fault location m (pu)",
    "rf": "Fault resistance (ohm)",
    "n": "Number of inverter units",
    "zth": "Grid impedance (multiple of the entered value)",
    "imax": "Current limit (pu)",
    "vth": "Grid voltage (pu)",
    "iq_offset": "Reactive-current offset (pu)",
    "k_ratio": "Negative- to positive-sequence K ratio",
    "vpre": "Pre-fault voltage (pu)",
}


def solve_sweep_point(case, fault, grid, op, name, value):
    """Range of K for one fault with one input replaced by `value`."""
    if name not in SWEEPS:
        raise CaseError(f"Unknown sweep '{name}'. Use one of {', '.join(SWEEPS)}.")
    case = {**case, "plant": dict(case["plant"]), "control": dict(case["control"])}
    fault, grid, op = dict(fault), dict(grid), dict(op)
    if name in ("m", "rf"):
        fault[name] = value
    elif name in ("n", "imax"):
        case["plant"][name] = value
    elif name == "k_ratio":
        case["control"][name] = value
    elif name == "vth":
        grid["vth"] = value
    elif name == "zth":
        for key in ("r1", "x1", "r2", "x2", "r0", "x0"):
            grid[key] = float(grid[key]) * value
    elif name == "iq_offset":
        op[name] = value
    else:
        op.update(vpre=value, vpre_mode="enter")
    return solve_fault(case, fault, grid, op)


# --------------------------------------------------------------------------
# 6. Command line
# --------------------------------------------------------------------------

def range_text(r):
    if r["empty"]:
        return "none"
    if r["unbounded"]:
        return f"K >= {r['k_min']:.2f}"
    if r["to_limit"]:
        return f"K >= {r['k_min']:.2f} (checked up to {r['k'][-1]:g})"
    return f"{r['k_min']:.2f} to {r['k_max']:.2f}"


def main(argv=None):
    parser = argparse.ArgumentParser(description="Range of the K-factor that keeps a plant synchronized.")
    parser.add_argument("case", help="case file (JSON), for example plant_240MVA.json")
    parser.add_argument("--csv", metavar="FILE", help="also write the range of every fault to a CSV file")
    args = parser.parse_args(argv)
    try:
        with open(args.case, encoding="utf-8") as handle_:
            case = json.load(handle_)
        out = solve_case(case)
    except (OSError, json.JSONDecodeError, CaseError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    except KeyError as error:
        print(f"Error: the case file has no {error} entry.", file=sys.stderr)
        return 1

    width = max(len(t) for t in out["labels"])
    print(f"{'Fault':<{width}}  Range of K")
    for text, r in zip(out["labels"], out["faults"]):
        print(f"{text:<{width}}  {range_text(r)}")
    common = out["common_range"]
    print()
    if common is None:
        print("Common range:   none")
    elif common["max"] is None:
        print(f"Common range:   K >= {common['min']:.2f}")
    else:
        print(f"Common range:   {common['min']:.2f} to {common['max']:.2f}")
    if out["selected_k"] is not None:
        covered = out["count"] - len(out["not_covered"])
        print(f"Recommended K:  {out['selected_k']:.2f} (covers {covered} of {out['count']} faults)")
    for i in out["not_covered"]:
        print(f"Not covered:    {out['labels'][i]}")
    for note in out["notes"]:
        print(f"Note:           {note}")

    if args.csv:
        with open(args.csv, "w", newline="", encoding="utf-8") as file:
            writer = csv.writer(file)
            writer.writerow(["fault", "k_min", "k_max", "status"])
            for text, r in zip(out["labels"], out["faults"]):
                status = "none" if r["empty"] else "no upper end" if r["unbounded"] else "open to search limit" if r["to_limit"] else "bounded"
                writer.writerow([text, r["k_min"], r["k_max"], status])
        print(f"\nWrote {args.csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
