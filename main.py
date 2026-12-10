import os

TABLE = bytes.maketrans(b' \n', b',,')
ONES_CACHE = {}
SCAN = None


def parse(data):
    # Large batches parse faster through the C JSON scanner (the input is
    # decimal integers separated by one space / LF, so swapping those
    # separators for commas gives a JSON array). Importing _json alone
    # avoids the heavy json package; any failure falls back to map(int).
    global SCAN
    if len(data) > 40000:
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
            body = data.translate(TABLE)
            if body.endswith(b','):
                body = body[:-1]
            return SCAN('[' + body.decode() + ']', 0)[0]
        except Exception:
            pass
    return list(map(int, data.split()))


def swar_cap(ws, vs, W, bound):
    # DP over capacities packed into one big integer, B bits per capacity.
    # Field i (from the low end) holds the best value for capacity W-i, so
    # taking an item is a right shift and no field mask is needed. B is
    # sized from an upper bound on the optimum, not the total value.
    B = bound.bit_length() + 1
    bits = (W + 1) * B
    if bits <= 4096:
        ent = ONES_CACHE.get((W, B))
        if ent is None:
            ones = ((1 << bits) - 1) // ((1 << B) - 1)
            ent = (ones, ones << (B - 1))
            ONES_CACHE[(W, B)] = ent
        ones, H = ent
    else:
        ones = ((1 << bits) - 1) // ((1 << B) - 1)
        H = ones << (B - 1)
    sh = B - 1
    dp = 0
    for w, v in zip(ws, vs):
        if v:
            s = w * B
            cand = (dp >> s) + v * (ones >> s)
            # Fieldwise max(dp, cand): t's high bit per field marks
            # dp >= cand, m expands that to the low bits of the field,
            # t & m is dp - cand where dp >= cand and 0 elsewhere.
            t = (dp | H) - cand
            m = t & H
            m -= m >> sh
            dp = cand + (t & m)
    return dp & ((1 << B) - 1)


def swar_val(ws, vs, W, bound):
    # DP over values packed the same way, truncated at the optimum bound:
    # field i holds the least weight achieving value bound-i
    # (INF = W+1 when unreachable).
    INF = W + 1
    need = (INF + max(ws)).bit_length() + 1
    B = ((need + 7) // 8) * 8
    ones = ((1 << ((bound + 1) * B)) - 1) // ((1 << B) - 1)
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
    data = dp.to_bytes((bound + 1) * (B >> 3), "little")
    if B in (8, 16, 32, 64):
        arr = memoryview(data).cast({8: "B", 16: "H", 32: "I", 64: "Q"}[B])
        for i, x in enumerate(arr):
            if x <= W:
                return bound - i
    else:
        step = B >> 3
        for i in range(bound + 1):
            if int.from_bytes(data[i * step:(i + 1) * step], "little") <= W:
                return bound - i
    return 0


def frontier(ws, vs, W, limit):
    # Nondominated (weight, value) pairs in parallel lists, both
    # ascending. Returns None if the frontier grows past limit.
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
        if len(gw) > limit:
            return None
        fw, fv = gw, gv
    return fv[-1]


def mitm(ws, vs, W):
    from bisect import bisect_right

    n = len(ws)
    h = n // 2

    def enum(a, b):
        pairs = [(0, 0)]
        for w, v in zip(ws[a:b], vs[a:b]):
            pairs += [(x + w, y + v) for x, y in pairs if x + w <= W]
        pairs.sort()
        out = []
        best = -1
        for x, y in pairs:
            if y > best:
                out.append((x, y))
                best = y
        return out

    A = enum(0, h)
    B = enum(h, n)
    bw = [x for x, y in B]
    bv = [y for x, y in B]
    ans = 0
    for x, y in A:
        i = bisect_right(bw, W - x) - 1
        if i >= 0:
            s = y + bv[i]
            if s > ans:
                ans = s
    return ans


def solve_case(ws, vs, W):
    if W == 0 or not ws:
        return 0
    if sum(ws) <= W:
        return sum(vs)
    if max(ws) > W:
        idx = [i for i, w in enumerate(ws) if w <= W and vs[i]]
        if not idx:
            return 0
        ws = [ws[i] for i in idx]
        vs = [vs[i] for i in idx]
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
                b.sort(reverse=True)
                del b[k:]
            ws.extend([w] * len(b))
            vs.extend(b)
        n = len(ws)
        if sum(ws) <= W:
            return sum(vs)
    total_v = sum(vs)
    if total_v == 0:
        return 0
    bound = total_v
    if n >= 40:
        # Lagrangian upper bound on the optimum value at the marginal
        # efficiency lam: lam*W + sum(max(0, v - lam*w)), evaluated from
        # the efficiency-sorted prefix; the margin covers float error.
        # The bound sizes the packed DP fields / truncates the value DP.
        effs = [v / w for w, v in zip(ws, vs)]
        idx = sorted(range(n), key=effs.__getitem__, reverse=True)
        acc = pref_w = pref_v = 0
        lam = None
        for i in idx:
            w = ws[i]
            if acc + w >= W:
                lam = effs[i]
                break
            acc += w
            pref_w += w
            pref_v += vs[i]
        if lam is not None:
            b = lam * W + pref_v - lam * pref_w
            bound = int(b) + 2 + int(b * 1e-9)
            if bound > total_v:
                bound = total_v
    cap_bits = (W + 1) * (bound.bit_length() + 1)
    need = (2 * W + 1).bit_length() + 1
    val_b = ((need + 7) // 8) * 8
    val_bits = (bound + 1) * val_b
    best_bits = cap_bits if cap_bits < val_bits else val_bits
    if n <= 34 and best_bits > 90000:
        # Huge weights and values with few items: frontier, falling back
        # to meet-in-the-middle if the frontier grows too large.
        r = frontier(ws, vs, W, 2500)
        return r if r is not None else mitm(ws, vs, W)
    if best_bits > 4000000:
        # Outside the stated bounds; stay exact without a huge allocation.
        return frontier(ws, vs, W, 1 << 62)
    if cap_bits <= val_bits + (bound * 256) // n:
        return swar_cap(ws, vs, W, bound)
    return swar_val(ws, vs, W, bound)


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
            out.append(swar_cap(ws, vs, W, tv) if tv and W else 0)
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
