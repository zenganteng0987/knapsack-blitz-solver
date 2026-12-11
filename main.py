# Exact 0/1 knapsack, fastest exact method per case: reduced-cost
# fixing shrinks the instance to a core, then packed-integer DP,
# branch and bound, or meet-in-the-middle finishes it exactly.
import os
from bisect import bisect_right
from heapq import nlargest

TABLE = bytes.maketrans(b" \n", b",,")
SCAN = None
ONES_CACHE = {}


def parse(data):
    global SCAN
    if len(data) > 4000:
        try:
            if SCAN is None:
                import _json

                class Ctx:
                    object_hook = None
                    object_pairs_hook = None
                    parse_int = int
                    parse_float = float
                    parse_constant = float
                    strict = True
                    memo = {}

                SCAN = _json.make_scanner(Ctx())
            s = data.translate(TABLE).decode()
            # A trailing separator becomes a trailing comma; appending a
            # dummy 0 keeps the array valid without copying the body to
            # slice the comma off. The extra element is never read.
            if s.endswith(","):
                return SCAN("[" + s + "0]", 0)[0]
            return SCAN("[" + s + "]", 0)[0]
        except Exception:
            pass
    return list(map(int, data.split()))


def ones_fields(fields, B):
    # Integer with a 1 at the bottom of each of `fields` fields of B bits,
    # built by doubling instead of a big division.
    ones = 1
    k = 1
    while k < fields:
        step = k if k < fields - k else fields - k
        ones |= ones << (step * B)
        k += step
    return ones


def swar_cap(ws, vs, W, bound):
    # DP over capacities packed into one big integer, B bits per capacity.
    # Field i (from the low end) holds the best value for capacity W-i, so
    # taking an item is a right shift. B is sized from an upper bound on
    # the optimum: one guard bit above the bound's bit length.
    B = bound.bit_length() + 1
    if (W + 1) * B <= 8192:
        ent = ONES_CACHE.get((W, B))
        if ent is None:
            ones = ones_fields(W + 1, B)
            ent = (ones, ones << (B - 1))
            ONES_CACHE[(W, B)] = ent
        ones, H = ent
    else:
        ones = ones_fields(W + 1, B)
        H = ones << (B - 1)
    sh = B - 1
    dp = 0
    for w, v in zip(ws, vs):
        if v and w <= W:
            s = w * B
            cand = (dp >> s) + v * (ones >> s)
            # Fieldwise max(dp, cand): the high bit of t per field marks
            # dp >= cand; m expands it to the field's low bits, so t & m
            # is dp - cand where dp >= cand and 0 elsewhere.
            t = (dp | H) - cand
            m = t & H
            m -= m >> sh
            dp = cand + (t & m)
    return dp & ((1 << B) - 1)


def swar_val(ws, vs, W, bound):
    # DP over values packed the same way, truncated at the optimum bound:
    # field i holds the least weight achieving value bound-i
    # (INF = W+1 when unreachable). Field width is exact, not rounded up
    # to a whole number of bytes; the answer is read back with one
    # fieldwise comparison instead of unpacking the integer.
    if bound <= 0 or not ws:
        return 0
    INF = W + 1
    B = (INF + max(ws)).bit_length() + 1
    ones = ones_fields(bound + 1, B)
    H = ones << (B - 1)
    sh = B - 1
    dp = INF * (ones - (1 << (bound * B)))
    cache = {}
    for w, v in zip(ws, vs):
        if v:
            ent = cache.get(v)
            if ent is None:
                s = v * B
                ov = ones >> s
                ent = (s, ov, INF * (ones - ov))
                cache[v] = ent
            s, ov, top = ent
            cand = (dp >> s) + w * ov + top
            # Fieldwise min(dp, cand), same trick as swar_cap.
            t = (dp | H) - cand
            m = t & H
            m -= m >> sh
            dp -= t & m
    # High bit of t's field i is set exactly when that field's weight
    # exceeds W; the lowest clear high bit gives the best value.
    t = (dp | H) - INF * ones
    inv = H & ~t
    i = ((inv & -inv).bit_length() - B) // B
    return bound - i


def frontier(ws, vs, W):
    # Nondominated (weight, value) pairs in parallel lists, both ascending.
    fw = [0]
    fv = [0]
    for w, v in zip(ws, vs):
        if not v:
            continue
        sw = [x + w for x in fw]
        sv = [y + v for y in fv]
        n = len(fw)
        m = 0
        while m < n and sw[m] <= W:
            m += 1
        gw = []
        gv = []
        i = j = 0
        best = -1
        while i < n or j < m:
            if j >= m or (i < n and (fw[i] < sw[j]
                                     or (fw[i] == sw[j] and fv[i] >= sv[j]))):
                x = fw[i]
                y = fv[i]
                i += 1
            else:
                x = sw[j]
                y = sv[j]
                j += 1
            if y > best:
                gw.append(x)
                gv.append(y)
                best = y
        fw, fv = gw, gv
    return fv[-1]


def mitm(ws, vs, W):
    # Meet in the middle with each subset encoded as one integer
    # (weight << shift) | value, so enumeration is integer addition and
    # sorting compares plain integers instead of tuples.
    total_v = sum(vs)
    if not total_v:
        return 0
    shift = total_v.bit_length()
    mask = (1 << shift) - 1
    n = len(ws)
    h = n // 2

    def enum(a, b):
        pairs = [0]
        if sum(ws[a:b]) <= W:
            for i in range(a, b):
                c = (ws[i] << shift) | vs[i]
                pairs += [x + c for x in pairs]
        else:
            for i in range(a, b):
                w = ws[i]
                c = (w << shift) | vs[i]
                pairs += [x + c for x in pairs if (x >> shift) + w <= W]
        pairs.sort()
        ow = []
        ov = []
        best = -1
        for x in pairs:
            y = x & mask
            if y > best:
                ow.append(x >> shift)
                ov.append(y)
                best = y
        return ow, ov

    aw, av = enum(0, h)
    bw, bv = enum(h, n)
    ans = 0
    j = 0
    nb = len(bw)
    for i in range(len(aw) - 1, -1, -1):
        lim = W - aw[i]
        while j < nb and bw[j] <= lim:
            j += 1
        if j:
            s = av[i] + bv[j - 1]
            if s > ans:
                ans = s
    return ans


class _Abort(Exception):
    pass


def branch_bound(ws, vs, W, lb, budget):
    # Depth-first branch and bound over items already sorted by decreasing
    # value per weight. The bound at a node is the fractional-knapsack
    # value of the remaining items, found from prefix sums by bisection.
    # Returns None if the node budget runs out (caller falls back).
    n = len(ws)
    eff = [v / w for w, v in zip(ws, vs)]
    pref_w = [0]
    pref_v = [0]
    for w, v in zip(ws, vs):
        pref_w.append(pref_w[-1] + w)
        pref_v.append(pref_v[-1] + v)
    best = lb
    nodes = 0

    def dfs(i, room, val):
        nonlocal best, nodes
        nodes += 1
        if nodes > budget:
            raise _Abort
        if val > best:
            best = val
        if i == n:
            return
        k = bisect_right(pref_w, pref_w[i] + room, i, n) - 1
        bound = val + (pref_v[k] - pref_v[i])
        if k < n:
            bound += (room - (pref_w[k] - pref_w[i])) * eff[k]
        # The subtree optimum is an integer at most the true fractional
        # bound; the margin covers float rounding in the bound.
        if bound < best + 1 - bound * 1e-12:
            return
        w = ws[i]
        if w <= room:
            dfs(i + 1, room - w, val + vs[i])
        dfs(i + 1, room, val)

    try:
        dfs(0, W, 0)
    except _Abort:
        return None
    return best


def core_fix(ws, vs, W):
    # Reduced-cost fixing at the marginal efficiency lam = vb/wb of the
    # break item. The Lagrangian bound UB = lam*W + sum(max(0, v-lam*w))
    # and a greedy lower bound LB bracket the optimum; an item whose
    # reduced cost |v - lam*w| exceeds UB-LB is in every optimal solution
    # (positive) or in none (negative), so only the remaining core items
    # need an exact method. All comparisons are exact integer arithmetic
    # scaled by wb. Returns (solved, core_ws, core_vs, W2, in_v, lb_core,
    # bound_core); core lists are in decreasing-efficiency order.
    n = len(ws)
    effs = [v / w for w, v in zip(ws, vs)]
    idx = sorted(range(n), key=effs.__getitem__, reverse=True)
    pref_w = 0
    pref_v = 0
    wb = vb = None
    for i in idx:
        w = ws[i]
        if pref_w + w > W:
            wb = w
            vb = vs[i]
            break
        pref_w += w
        pref_v += vs[i]
    if wb is None:
        return (pref_v, [], [], W, 0, 0, 0)
    # sum of positive reduced costs, scaled: items before the break have
    # efficiency at least lam, the rest at most lam.
    ub_scaled = vb * W + wb * pref_v - vb * pref_w
    room = W
    lb = 0
    for i in idx:
        w = ws[i]
        if w <= room:
            room -= w
            lb += vs[i]
    # The best single item can beat the efficiency greedy; a tighter LB
    # shrinks the gap and fixes more items.
    top = max(vs)
    if top > lb:
        lb = top
    if ub_scaled < (lb + 1) * wb:
        return (lb, [], [], W, 0, 0, 0)
    gap = ub_scaled - lb * wb
    core_ws = []
    core_vs = []
    in_w = 0
    in_v = 0
    core_v = 0
    for i in idx:
        w = ws[i]
        v = vs[i]
        if not v:
            continue
        rc = v * wb - vb * w
        if rc > gap:
            in_w += w
            in_v += v
        elif rc >= -gap:
            core_ws.append(w)
            core_vs.append(v)
            core_v += v
    bound_core = ub_scaled // wb - in_v
    if bound_core > core_v:
        bound_core = core_v
    return (None, core_ws, core_vs, W - in_w, in_v, lb - in_v, bound_core)


def solve_case(ws, vs, W):
    if W == 0 or not ws:
        return 0
    if sum(ws) <= W:
        return sum(vs)
    if max(ws) > W:
        if W > 10000000:
            # Most items are usually usable here; one pass for the usable
            # sums often settles the case without building filtered lists.
            sw = 0
            sv = 0
            for w, v in zip(ws, vs):
                if w <= W:
                    sw += w
                    sv += v
            if sw <= W:
                return sv
        ows = []
        ovs = []
        for w, v in zip(ws, vs):
            if w <= W and v:
                ows.append(w)
                ovs.append(v)
        ws, vs = ows, ovs
        if not ws:
            return 0
        if sum(ws) <= W:
            return sum(vs)
    n = len(ws)
    if W <= 5000 and n > 8 * (W + 1):
        # Many items, small capacity: per weight only the best W // w
        # values can ever be taken together.
        buckets = [[] for _ in range(W + 1)]
        for w, v in zip(ws, vs):
            if v:
                buckets[w].append(v)
        ws = []
        vs = []
        for w in range(1, W + 1):
            b = buckets[w]
            k = W // w
            if len(b) > k:
                b = nlargest(k, b)
            ws.extend([w] * len(b))
            vs.extend(b)
        n = len(ws)
        if sum(ws) <= W:
            return sum(vs)
    total_v = sum(vs)
    if total_v == 0:
        return 0
    in_v = 0
    lb = 0
    bound = total_v
    eff_sorted = False
    if n >= 20:
        solved, ws, vs, W, in_v, lb, bound = core_fix(ws, vs, W)
        if solved is not None:
            return solved
        n = len(ws)
        if n == 0:
            return in_v
        if sum(ws) <= W:
            return in_v + sum(vs)
        eff_sorted = True
    cap_bits = (W + 1) * (bound.bit_length() + 1)
    val_b = (W + 1 + max(ws)).bit_length() + 1
    val_bits = (bound + 1) * val_b
    best_bits = cap_bits if cap_bits < val_bits else val_bits
    if n <= 34 and best_bits > 90000:
        # Huge weights and values with few items: branch and bound with a
        # node budget, falling back to meet-in-the-middle.
        if not eff_sorted:
            pairs = sorted(zip(ws, vs), key=lambda x: -x[1] / x[0])
            ws = [x[0] for x in pairs]
            vs = [x[1] for x in pairs]
        r = branch_bound(ws, vs, W, lb, 22000)
        return in_v + (r if r is not None else mitm(ws, vs, W))
    if best_bits > 4000000:
        # Outside the stated bounds; stay exact without a huge allocation.
        return in_v + frontier(ws, vs, W)
    if cap_bits <= val_bits + (bound * 256) // n:
        return in_v + swar_cap(ws, vs, W, bound)
    return in_v + swar_val(ws, vs, W, bound)


def solve_bytes(data):
    if not data.strip():
        return []
    nums = parse(data)
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n = nums[p]
        W = nums[p + 1]
        p += 2
        ws = nums[p:p + 2 * n:2]
        vs = nums[p + 1:p + 2 * n:2]
        p += 2 * n
        if n <= 20 and W <= 1000:
            tv = sum(vs)
            if not tv or not W:
                out.append(0)
                continue
            B = tv.bit_length() + 1
            ent = ONES_CACHE.get((W, B))
            if ent is None:
                ones = ones_fields(W + 1, B)
                ent = (ones, ones << (B - 1))
                ONES_CACHE[(W, B)] = ent
            ones, H = ent
            sh = B - 1
            dp = 0
            for w, v in zip(ws, vs):
                if v and w <= W:
                    s = w * B
                    cand = (dp >> s) + v * (ones >> s)
                    tt = (dp | H) - cand
                    m = tt & H
                    m -= m >> sh
                    dp = cand + (tt & m)
            out.append(dp & ((1 << B) - 1))
        else:
            out.append(solve_case(ws, vs, W))
    return out


if __name__ == "__main__":
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    ans = solve_bytes(data)
    with open("/output/" + name.rsplit(".", 1)[0] + ".out", "wb") as f:
        f.write(("\n".join(map(str, ans)) + "\n").encode())
