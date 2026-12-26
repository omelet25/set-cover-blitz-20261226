"""Exact minimum set cover, pure Python.

Pipeline per instance: dedupe and dominance reduction, rarity
reordering of the elements, a quantized dual-ascent lower bound,
a width-48 beam upper bound (bucket selection by remaining
popcount), then a decision DFS that branches on the uncovered
element with the fewest available sets, bans earlier siblings,
skips dominated candidates, and prunes with a packed-gain bound
(one gain byte per set inside a single integer, so the sum of
the largest ``room`` gains is a few byte counts) plus the dual
weight bound.  Failed states are memoized by (uncovered, banned)
at shallow depth.  Room budgets run from the upper bound down,
sharing the memo.  No approximation or budget cut-off is used.
"""

import os

S = 15
BEAM_WIDTH = 48


def solve(U, raw_lists):
    if U == 0:
        return 0
    full0 = (1 << U) - 1
    seen = set()
    union = 0
    for lst in raw_lists:
        s = 0
        for e in lst:
            s |= 1 << e
        union |= s
        if s:
            seen.add(s)
    if union != full0:
        return -1
    cand = sorted(seen, key=int.bit_count, reverse=True)
    kept = []
    by_elem = {}
    for s in cand:
        e = (s & -s).bit_length() - 1
        dominated = False
        for t in by_elem.get(e, ()):
            if s | t == t:
                dominated = True
                break
        if dominated:
            continue
        kept.append(s)
        m = s
        while m:
            b = m & -m
            by_elem.setdefault(b.bit_length() - 1, []).append(s)
            m ^= b
    deg = [0] * U
    lists = []
    for s in kept:
        lst = []
        m = s
        while m:
            b = m & -m
            e = b.bit_length() - 1
            lst.append(e)
            deg[e] += 1
            m ^= b
        lists.append(lst)
    order = sorted(range(U), key=lambda e: deg[e])
    pos = [0] * U
    for i, e in enumerate(order):
        pos[e] = i
    sets = []
    newlists = []
    for lst in lists:
        nl = [pos[e] for e in lst]
        newlists.append(nl)
        s = 0
        for e in nl:
            s |= 1 << e
        sets.append(s)
    M = len(sets)
    full = (1 << U) - 1
    elem_sets = [[] for _ in range(U)]
    dec = [0] * U
    packed0 = 0
    dec_count = [0] * M
    setmask = [0] * M
    for i, nl in enumerate(newlists):
        packed0 |= len(nl) << (8 * i)
        bit = 1 << (8 * i)
        v = 0
        sm = 0
        for e in nl:
            elem_sets[e].append(i)
            dec[e] |= bit
            v |= 1 << (8 * e)
            sm |= 0xFF << (8 * e)
        dec_count[i] = v
        setmask[i] = sm
    counts0 = 0
    for e in range(U):
        counts0 |= len(elem_sets[e]) << (8 * e)
    w = [0] * U
    slack = [S] * M
    for e in range(U):
        d = S
        for i in elem_sets[e]:
            if slack[i] < d:
                d = slack[i]
        if d:
            w[e] = d
            for i in elem_sets[e]:
                slack[i] -= d
    total_w = sum(w)
    lb = (total_w + S - 1) // S
    nsets = [full ^ s for s in sets]
    states = [full]
    depth = 0
    while True:
        if 0 in states:
            ub = depth
            break
        nxt = set()
        add = nxt.add
        for rem in states:
            e = (rem & -rem).bit_length() - 1
            for i in elem_sets[e]:
                add(rem & nsets[i])
        buckets = [[] for _ in range(U + 1)]
        for rem in nxt:
            buckets[rem.bit_count()].append(rem)
        states = []
        for b in buckets:
            states.extend(b)
            if len(states) >= BEAM_WIDTH:
                break
        states = states[:BEAM_WIDTH]
        depth += 1
    if lb >= ub:
        return ub
    shift = 8 * M
    mask_dec = (1 << shift) - 1
    comb_elem = [dec[e] | (w[e] << shift) for e in range(U)]
    comb_memo = {}
    maxgain = max(len(nl) for nl in newlists)

    def dfs(rem, banned, room, wleft, packed, counts, memo, avail_mask, covmask):
        if rem == 0:
            return True
        if room == 0 or wleft > room * S:
            return False
        gains = packed.to_bytes(M, "little")
        need = rem.bit_count()
        if room == 1:
            return gains.count(need) > 0
        r = room
        total = 0
        v = maxgain if maxgain < need else need
        while v > 0:
            c = gains.count(v)
            if c >= r:
                total += r * v
                r = 0
                break
            if c:
                total += c * v
                r -= c
                if total >= need:
                    break
            v -= 1
            if total + r * v < need:
                return False
        if total < need:
            return False
        key = None
        if room >= 5:
            key = (rem, banned)
            if key in memo:
                return False
        cb = (counts | covmask).to_bytes(U, "little")
        best = min(cb)
        if best == 0:
            if key is not None:
                memo.add(key)
            return False
        e = cb.index(best)
        cands = [i for i in elem_sets[e] if not (banned >> i) & 1]
        cands.sort(key=gains.__getitem__, reverse=True)
        ban = banned
        am = avail_mask
        pk = packed
        earlier = []
        for i in cands:
            s = sets[i]
            cov = s & rem
            dominated = False
            for ec in earlier:
                if cov | ec == ec:
                    dominated = True
                    break
            if dominated:
                ban |= 1 << i
                counts -= dec_count[i]
                am &= ~(0xFF << (8 * i))
                pk &= am
                continue
            earlier.append(cov)
            comb = comb_memo.get(cov)
            if comb is None:
                comb = 0
                mm = cov
                while mm:
                    b = mm & -mm
                    comb += comb_elem[b.bit_length() - 1]
                    mm ^= b
                comb_memo[cov] = comb
            decv = comb & mask_dec
            nw = wleft - (comb >> shift)
            am_i = am & ~(0xFF << (8 * i))
            if dfs(rem & ~s, ban | (1 << i), room - 1, nw,
                   (pk - (decv & am)) & am_i, counts - dec_count[i],
                   memo, am_i, covmask | setmask[i]):
                return True
            ban |= 1 << i
            counts -= dec_count[i]
            am = am_i
            pk &= am
        if key is not None:
            memo.add(key)
        return False

    best = ub
    memo = set()
    avail0 = (1 << (8 * M)) - 1
    for k in range(ub - 1, lb - 1, -1):
        if dfs(full, 0, k, total_w, packed0, counts0, memo, avail0, 0):
            best = k
        else:
            break
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    it = iter(data)
    T = next(it)
    out = []
    for _ in range(T):
        U = next(it)
        M = next(it)
        lists = []
        for _ in range(M):
            k = next(it)
            lists.append([next(it) for _ in range(k)])
        out.append(str(solve(U, lists)))
    stem = name[:-3]
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
