# Exact 0/1 knapsack. Per case the cheapest exact method wins:
# reduced-cost fixing shrinks the instance to a core, then branch and
# bound (tight fractional bound on a small core), packed-integer DP
# over capacities or values, meet-in-the-middle, or a nondominated
# frontier finishes it.
import os
from bisect import bisect_right
from functools import reduce
from heapq import nlargest
from math import gcd

# Space/LF/tab become commas for the JSON scanner; CR becomes a space
# (JSON whitespace), so CRLF input stays valid.
TABLE = bytes.maketrans(b" \n\t\r", b",,, ")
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
            # dummy 0 keeps the array valid without slicing the body.
            # The extra element is never read.
            if s.endswith(","):
                return SCAN("[" + s + "0]", 0)[0]
            return SCAN("[" + s + "]", 0)[0]
        except Exception:
            pass
    return list(map(int, data.split()))


def ones_fields(fields, B):
    # Integer with a 1 at the bottom of each of `fields` fields of B
    # bits, built by doubling instead of a big division.
    ones = 1
    k = 1
    while k < fields:
        step = k if k < fields - k else fields - k
        ones |= ones << (step * B)
        k += step
    return ones


def swar_cap(ws, vs, W, bound):
    # DP over capacities packed into one big integer, B bits per
    # capacity. Field i (from the low end) holds the best value for
    # capacity W-i, so taking an item is a right shift. B is sized
    # from an upper bound on the optimum: one guard bit above it.
    # Shifted ones-masks are cached per weight when weights repeat.
    B = bound.bit_length() + 1
    ones = ones_fields(W + 1, B)
    H = ones << (B - 1)
    sh = B - 1
    mask = (1 << B) - 1
    dp = 0
    if W <= 8192 and len(ws) > W // 4:
        cache = {}
        get = cache.get
        for idx, (w, v) in enumerate(zip(ws, vs)):
            if v and w <= W:
                ent = get(w)
                if ent is None:
                    s = w * B
                    ent = (s, ones >> s)
                    cache[w] = ent
                s, ov = ent
                cand = (dp >> s) + v * ov
                # Fieldwise max(dp, cand): the high bit of t per field
                # marks dp >= cand; m expands it to the field's low
                # bits, so t & m is dp - cand where dp >= cand, else 0.
                t = (dp | H) - cand
                m = t & H
                m -= m >> sh
                dp = cand + (t & m)
                if idx & 31 == 31 and dp & mask == bound:
                    break
    else:
        for w, v in zip(ws, vs):
            if v and w <= W:
                s = w * B
                cand = (dp >> s) + v * (ones >> s)
                t = (dp | H) - cand
                m = t & H
                m -= m >> sh
                dp = cand + (t & m)
    return dp & mask


def swar_val(ws, vs, W, bound):
    # DP over values packed the same way, truncated at the optimum
    # bound: field i holds the least weight achieving value bound-i
    # (INF = W+1 when unreachable). The answer is read back with one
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
    get = cache.get
    for w, v in zip(ws, vs):
        if v:
            ent = get(v)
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
    # Nondominated (weight, value) pairs in parallel lists, both
    # ascending.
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
        gw_append = gw.append
        gv_append = gv.append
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
                gw_append(x)
                gv_append(y)
                best = y
        fw, fv = gw, gv
    return fv[-1]


def mitm(ws, vs, W):
    # Meet in the middle with each subset encoded as one integer
    # (weight << shift) | value, so enumeration is integer addition
    # and sorting compares plain integers instead of tuples.
    total_v = sum(vs)
    if not total_v:
        return 0
    shift = total_v.bit_length()
    mask = (1 << shift) - 1
    n = len(ws)
    h = n // 2

    def enum(a, b, ws=ws, vs=vs, W=W, shift=shift, mask=mask):
        pairs = [0]
        if sum(ws[a:b]) <= W:
            for i in range(a, b):
                c = (ws[i] << shift) | vs[i]
                pairs += [x + c for x in pairs]
        else:
            for i in range(a, b):
                w = ws[i]
                c = (w << shift) | vs[i]
                # weight(x) <= W - w  iff  x < (W - w + 1) << shift,
                # since the value part is below 2**shift.
                lim = (W - w + 1) << shift
                pairs += [x + c for x in pairs if x < lim]
        pairs.sort()
        ow = []
        ov = []
        ow_append = ow.append
        ov_append = ov.append
        best = -1
        for x in pairs:
            y = x & mask
            if y > best:
                ow_append(x >> shift)
                ov_append(y)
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
    # Depth-first branch and bound over items already sorted by
    # decreasing value per weight. The bound at a node is the
    # fractional-knapsack value of the remaining items, found from
    # prefix sums by bisection. Returns None if the node budget runs
    # out (the caller falls back to another exact method).
    n = len(ws)
    eff = [v / w for w, v in zip(ws, vs)]
    pref_w = [0]
    pref_v = [0]
    for w, v in zip(ws, vs):
        pref_w.append(pref_w[-1] + w)
        pref_v.append(pref_v[-1] + v)
    total_w = pref_w[n]
    total_v = pref_v[n]
    best = lb
    nodes = 0

    def dfs(i, room, val, ws=ws, vs=vs, eff=eff, pref_w=pref_w,
            pref_v=pref_v, n=n, total_w=total_w, total_v=total_v,
            bisect_right=bisect_right, budget=budget):
        nonlocal best, nodes
        nodes += 1
        if nodes > budget:
            raise _Abort
        if val > best:
            best = val
        if i == n or room == 0:
            return
        if total_w - pref_w[i] <= room:
            cand = val + total_v - pref_v[i]
            if cand > best:
                best = cand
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
    # Reduced-cost fixing at the marginal efficiency lam = vb/wb of
    # the break item. The Lagrangian bound UB = lam*W + sum of
    # positive reduced costs and a greedy lower bound LB bracket the
    # optimum; an item whose reduced cost |v - lam*w| exceeds UB-LB
    # is in every optimal solution (positive) or in none (negative),
    # so only the remaining core items need an exact method. All
    # comparisons are exact integer arithmetic scaled by wb. Returns
    # (solved, core_ws, core_vs, W2, in_v, lb_core, bound_core);
    # core lists are in decreasing-efficiency order. Weights
    # must be positive.
    pairs = sorted(zip(ws, vs), key=lambda x: -x[1] / x[0])
    pref_w = 0
    pref_v = 0
    wb = vb = None
    for w, v in pairs:
        if pref_w + w > W:
            wb = w
            vb = v
            break
        pref_w += w
        pref_v += v
    if wb is None:
        return (pref_v, [], [], W, 0, 0, 0)
    ub_scaled = vb * W + wb * pref_v - vb * pref_w
    room = W
    lb = 0
    for w, v in pairs:
        if w <= room:
            room -= w
            lb += v
    # The best single item can beat the efficiency greedy; a tighter
    # LB shrinks the gap and fixes more items.
    top = max(vs)
    if top > lb:
        lb = top
    if ub_scaled < (lb + 1) * wb:
        return (lb, [], [], W, 0, 0, 0)
    gap = ub_scaled - lb * wb
    core_ws = []
    core_vs = []
    cw_append = core_ws.append
    cv_append = core_vs.append
    in_w = 0
    in_v = 0
    core_v = 0
    for w, v in pairs:
        if not v:
            continue
        rc = v * wb - vb * w
        if rc > gap:
            in_w += w
            in_v += v
        elif rc >= -gap:
            cw_append(w)
            cv_append(v)
            core_v += v
    bound_core = ub_scaled // wb - in_v
    if bound_core > core_v:
        bound_core = core_v
    return (None, core_ws, core_vs, W - in_w, in_v, lb - in_v,
            bound_core)


def solve_case(ws, vs, W):
    if W < 0 or not ws:
        return 0
    if W == 0:
        return sum(v for w, v in zip(ws, vs) if w == 0 and v > 0)
    if sum(ws) <= W:
        return sum(vs)
    free = 0
    if 0 in ws:
        # Zero-weight items are always taken; removing them also
        # keeps every efficiency division safe.
        kept_w = []
        kept_v = []
        for w, v in zip(ws, vs):
            if w == 0:
                if v > 0:
                    free += v
            elif v > 0:
                kept_w.append(w)
                kept_v.append(v)
        ws, vs = kept_w, kept_v
        if not ws:
            return free
        if sum(ws) <= W:
            return free + sum(vs)
    if max(ws) > W:
        # Most items are usually usable here; one pass for the usable
        # sums often settles the case without building filtered lists.
        if W > 10000000:
            sw = 0
            sv = 0
            for w, v in zip(ws, vs):
                if w <= W:
                    sw += w
                    sv += v
            if sw <= W:
                return free + sv
        pairs = [(w, v) for w, v in zip(ws, vs) if w <= W and v]
        if pairs:
            ws = [x[0] for x in pairs]
            vs = [x[1] for x in pairs]
        else:
            ws, vs = [], []
        if not ws:
            return free
        if sum(ws) <= W:
            return free + sum(vs)
    n = len(ws)
    if W <= 2000000 and ws == vs:
        # Subset sum: reachable weights as a bitset, one shift-or per
        # item.
        bits = 1
        for w in ws:
            bits |= bits << w
        bits &= (1 << (W + 1)) - 1
        return free + bits.bit_length() - 1
    if n >= 50 and W <= 100000:
        # A common divisor of the weights and W shrinks every DP.
        # Sample first so the common gcd-1 case stays cheap.
        if reduce(gcd, ws[:32], W) > 1:
            g = reduce(gcd, ws, W)
            if g > 1:
                ws = [w // g for w in ws]
                W //= g
    if W <= 5000 and n > 8 * (W + 1):
        # Many items, small capacity: per weight only the best W // w
        # values can ever be taken together. A C sort beats nlargest
        # once the keep count is a fair fraction of the bucket.
        buckets = [[] for _ in range(W + 1)]
        for w, v in zip(ws, vs):
            if v:
                buckets[w].append(v)
        ws = []
        vs = []
        for w in range(1, W + 1):
            b = buckets[w]
            if not b:
                continue
            k = W // w
            if len(b) > k:
                if k == 1:
                    b = [max(b)]
                elif k * 4 > len(b):
                    b = sorted(b, reverse=True)[:k]
                else:
                    b = nlargest(k, b)
            ws.extend([w] * len(b))
            vs.extend(b)
        n = len(ws)
        if sum(ws) <= W:
            return free + sum(vs)
    in_v = 0
    lb = 0
    eff_sorted = False
    if n >= 20:
        solved, ws, vs, W, in_v, lb, bound = core_fix(ws, vs, W)
        if solved is not None:
            return free + solved
        n = len(ws)
        if n == 0:
            return free + in_v
        if sum(ws) <= W:
            return free + in_v + sum(vs)
        eff_sorted = True
    else:
        bound = sum(vs)
        if bound == 0:
            return free
    cap_bits = (W + 1) * (bound.bit_length() + 1)
    val_b = (W + 1 + max(ws)).bit_length() + 1
    val_bits = (bound + 1) * val_b
    best_bits = cap_bits if cap_bits < val_bits else val_bits
    if best_bits > 50000:
        # The core gap is usually tiny, so branch and bound finishes
        # far sooner than a packed DP over a large bound. The budget
        # scales with the DP cost it replaces; on abort we fall
        # through to the DP / MITM / frontier below.
        if not eff_sorted:
            pairs = sorted(zip(ws, vs), key=lambda x: -x[1] / x[0])
            ws = [x[0] for x in pairs]
            vs = [x[1] for x in pairs]
            eff_sorted = True
        budget = n * best_bits // 3000
        if budget < 3000:
            budget = 3000
        elif budget > 90000:
            budget = 90000
        if n <= 34 and budget > 16000:
            budget = 16000
        r = branch_bound(ws, vs, W, lb, budget)
        if r is not None:
            return free + in_v + r
        if n <= 34:
            return free + in_v + mitm(ws, vs, W)
    if best_bits > 4000000:
        # Outside the stated bounds; stay exact without a huge
        # allocation.
        return free + in_v + frontier(ws, vs, W)
    if cap_bits <= val_bits + (bound * 256) // n:
        return free + in_v + swar_cap(ws, vs, W, bound)
    return free + in_v + swar_val(ws, vs, W, bound)


def solve_bytes(data):
    if not data.strip():
        return []
    nums = parse(data)
    t = nums[0]
    p = 1
    out = []
    append = out.append
    cache = ONES_CACHE
    for _ in range(t):
        n = nums[p]
        W = nums[p + 1]
        p += 2
        ws = nums[p:p + 2 * n:2]
        vs = nums[p + 1:p + 2 * n:2]
        p += 2 * n
        if n <= 24 and 0 < W <= 1000:
            tv = sum(vs)
            if not tv:
                append(0)
                continue
            B = tv.bit_length() + 1
            if n * (W + 1) * B <= 150000:
                # Inlined packed capacity DP with cached field masks
                # and per-weight shifted masks, shared across the
                # many small cases of a batch.
                ent = cache.get((W, B))
                if ent is None:
                    ones = ones_fields(W + 1, B)
                    ent = (ones, ones << (B - 1), B - 1, {},
                           (1 << B) - 1)
                    cache[(W, B)] = ent
                ones, H, sh, wcache, mask = ent
                get = wcache.get
                dp = 0
                for w, v in zip(ws, vs):
                    if v and w <= W:
                        e = get(w)
                        if e is None:
                            s = w * B
                            e = (s, ones >> s)
                            wcache[w] = e
                        s, ov = e
                        cand = (dp >> s) + v * ov
                        tt = (dp | H) - cand
                        m = tt & H
                        m -= m >> sh
                        dp = cand + (tt & m)
                append(dp & mask)
                continue
        append(solve_case(ws, vs, W))
    return out


if __name__ == "__main__":
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    ans = solve_bytes(data)
    with open("/output/" + name.rsplit(".", 1)[0] + ".out", "wb") as f:
        f.write(("\n".join(map(str, ans)) + "\n").encode())
