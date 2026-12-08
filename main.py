import os


def swar_cap(ws, vs, W, total_v):
    # DP over capacities packed into one big integer, B bits per capacity.
    # Field i (from the low end) holds the best value for capacity W-i, so
    # taking an item is a right shift and no field mask is needed.
    B = total_v.bit_length() + 1
    ones = ((1 << ((W + 1) * B)) - 1) // ((1 << B) - 1)
    H = ones << (B - 1)
    sh = B - 1
    dp = 0
    for w, v in zip(ws, vs):
        if v:
            s = w * B
            cand = (dp >> s) + v * (ones >> s)
            # Fieldwise max(dp, cand): t's high bit per field marks dp>=cand,
            # m expands that to the low bits of the field, t&m is dp-cand
            # where dp>=cand and 0 elsewhere. Values stay below 2**(B-1),
            # so no field ever carries or borrows into its neighbour.
            t = (dp | H) - cand
            m = t & H
            m -= m >> sh
            dp = cand + (t & m)
    return dp & ((1 << B) - 1)


def swar_val(ws, vs, W, total_v):
    # DP over values packed the same way: field i holds the least weight
    # achieving value total_v-i (INF = W+1 when unreachable).
    INF = W + 1
    need = (INF + max(ws)).bit_length() + 1
    B = ((need + 7) // 8) * 8
    ones = ((1 << ((total_v + 1) * B)) - 1) // ((1 << B) - 1)
    H = ones << (B - 1)
    sh = B - 1
    dp = INF * (ones - (1 << (total_v * B)))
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
    data = dp.to_bytes((total_v + 1) * (B >> 3), "little")
    if B in (8, 16, 32, 64):
        arr = memoryview(data).cast({8: "B", 16: "H", 32: "I", 64: "Q"}[B])
        for i, x in enumerate(arr):
            if x <= W:
                return total_v - i
    else:
        step = B >> 3
        for i in range(total_v + 1):
            if int.from_bytes(data[i * step : (i + 1) * step], "little") <= W:
                return total_v - i
    return 0


def frontier(ws, vs, W, limit):
    # Nondominated (weight, value) pairs, both ascending. Returns None if
    # the frontier grows past limit (caller falls back to another method).
    F = [(0, 0)]
    for w, v in zip(ws, vs):
        if not v:
            continue
        G = []
        append = G.append
        i = j = 0
        n = len(F)
        best = -1
        while i < n or j < n:
            if j < n and F[j][0] + w > W:
                j = n
            if i < n and (
                j >= n
                or F[i][0] < F[j][0] + w
                or (F[i][0] == F[j][0] + w and F[i][1] >= F[j][1] + v)
            ):
                x, y = F[i]
                i += 1
            elif j < n:
                x = F[j][0] + w
                y = F[j][1] + v
                j += 1
            else:
                break
            if y > best:
                append((x, y))
                best = y
        if len(G) > limit:
            return None
        F = G
    return F[-1][1]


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
        new_vs = [v for w, v in zip(ws, vs) if w <= W and v]
        ws = [w for w, v in zip(ws, vs) if w <= W and v]
        vs = new_vs
        if not ws:
            return 0
        if sum(ws) <= W:
            return sum(vs)
    n = len(ws)
    total_v = sum(vs)
    if total_v == 0:
        return 0
    cap_bits = (W + 1) * (total_v.bit_length() + 1)
    need = (2 * W + 1).bit_length() + 1
    val_b = ((need + 7) // 8) * 8
    val_bits = (total_v + 1) * val_b
    if W <= 5000 and n > 8 * (W + 1) and cap_bits <= val_bits:
        # Many items, small capacity: per weight only the best W//w values
        # can ever be taken together.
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
        total_v = sum(vs)
        cap_bits = (W + 1) * (total_v.bit_length() + 1)
        val_bits = (total_v + 1) * val_b
    best_bits = cap_bits if cap_bits < val_bits else val_bits
    if n <= 34 and best_bits > 60000:
        r = frontier(ws, vs, W, 2500)
        return r if r is not None else mitm(ws, vs, W)
    if best_bits > 4000000:
        # Outside the stated bounds; stay exact without a huge allocation.
        return frontier(ws, vs, W, 1 << 62)
    if best_bits > 90000 and n >= 40:
        r = frontier(ws, vs, W, best_bits // 500)
        if r is not None:
            return r
    if cap_bits <= val_bits + (total_v * 256) // n:
        return swar_cap(ws, vs, W, total_v)
    return swar_val(ws, vs, W, total_v)


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n = nums[p]
        W = nums[p + 1]
        p += 2
        ws = nums[p : p + 2 * n : 2]
        vs = nums[p + 1 : p + 2 * n : 2]
        p += 2 * n
        out.append(solve_case(ws, vs, W))
    return out


if __name__ == "__main__":
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    ans = solve_bytes(data)
    with open("/output/" + name.rsplit(".", 1)[0] + ".out", "wb") as f:
        f.write(("\n".join(map(str, ans)) + "\n").encode())
