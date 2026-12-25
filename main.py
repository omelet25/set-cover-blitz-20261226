"""Exact minimum set cover, tuned for small dense batches.

Method, in order:
  * reduction: duplicate and dominated subsets are dropped, and a subset
    that alone covers some element is forced into every cover;
  * elements are relabelled rarest-first so the low bits of the uncovered
    mask are the most constrained elements;
  * a quantised dual weighting (integer units, every subset's total
    weight bounded) gives a lower bound, and a greedy cover improved
    by a beam search over uncovered masks gives an upper one;
  * a decision search then tries k = lower, lower+1, ... subsets:
    branch on a rare uncovered element over the subsets covering it,
    with sibling exclusion (earlier candidates are banned in later
    branches), pruned by the dual weight of the uncovered elements,
    by the packed per-subset gains (one byte per subset inside a single
    integer, updated in parallel), and by a greedy packing bound.
"""

import os

BIT = tuple(1 << i for i in range(64))
DUAL_SCALE = 15


def _reduce(universe_size, subsets):
    """Drop duplicates/dominated subsets and apply forced subsets.

    Returns (forced_count, remaining_subsets, remaining_universe_mask,
    containing), where containing[e] lists the remaining subsets that
    hold element e, or None when some element is in no subset.
    """
    full = (1 << universe_size) - 1
    sets = list(dict.fromkeys(s for s in subsets if s))
    union = 0
    for s in sets:
        union |= s
    if union != full:
        return None
    forced = 0
    while sets:
        containing = [[] for _ in range(universe_size)]
        for j, s in enumerate(sets):
            m = s
            while m:
                b = m & -m
                containing[b.bit_length() - 1].append(j)
                m ^= b
        degree = [len(c) for c in containing]
        kept = []
        kept_index = []
        for j, s in enumerate(sets):
            # A dominator of s must contain s's rarest element.
            m = s
            rarest = -1
            rarest_degree = 1 << 30
            while m:
                b = m & -m
                e = b.bit_length() - 1
                if degree[e] < rarest_degree:
                    rarest_degree = degree[e]
                    rarest = e
                m ^= b
            dominated = False
            for t in containing[rarest]:
                if t != j and sets[t] != s and sets[t] | s == sets[t]:
                    dominated = True
                    break
            if not dominated:
                kept.append(s)
                kept_index.append(j)
        old_count = len(sets)
        sets = kept
        remap = [-1] * old_count
        for new_j, old_j in enumerate(kept_index):
            remap[old_j] = new_j
        containing = [[remap[j] for j in c if remap[j] >= 0]
                      for c in containing]
        remaining = 0
        for s in sets:
            remaining |= s
        forced_set = 0
        m = remaining
        while m:
            b = m & -m
            e = b.bit_length() - 1
            m ^= b
            if len(containing[e]) == 1:
                forced_set = sets[containing[e][0]]
                break
        if not forced_set:
            return forced, sets, remaining, containing
        forced += 1
        sets = [s & ~forced_set for s in sets]
        sets = [s for s in sets if s]
    return forced, [], 0, []


def _solve_one(universe_size, subsets):
    reduced = _reduce(universe_size, subsets)
    if reduced is None:
        return -1
    forced, sets, remaining, containing = reduced
    if not remaining:
        return forced

    # Relabel remaining elements rarest-first.
    elements = []
    m = remaining
    while m:
        b = m & -m
        elements.append(b.bit_length() - 1)
        m ^= b
    elements.sort(key=lambda e: len(containing[e]))
    position = {e: i for i, e in enumerate(elements)}
    relabelled = []
    for s in sets:
        t = 0
        m = s
        while m:
            b = m & -m
            t |= BIT[position[b.bit_length() - 1]]
            m ^= b
        relabelled.append(t)
    sets = relabelled
    containing = [containing[e] for e in elements]
    n = len(elements)
    count = len(sets)
    full = (1 << n) - 1

    # Quantised dual weights by round-robin ascent: in each round every
    # element whose containing subsets all still have slack gains one
    # unit.  Feasibility (subset weight <= DUAL_SCALE) is maintained
    # throughout, so ceil(total / DUAL_SCALE) is a lower bound, and the
    # weight of any uncovered remainder bounds the subsets still needed.
    scale = DUAL_SCALE
    slack = [scale] * count
    weight = [0] * n
    active = list(range(n))
    slack_get = slack.__getitem__
    for _ in range(scale):
        nxt = []
        for e in active:
            owners = containing[e]
            if min(map(slack_get, owners)) > 0:
                weight[e] += 1
                for j in owners:
                    slack[j] -= 1
                nxt.append(e)
        active = nxt
        if not active:
            break
    total_weight = sum(weight)
    lower = -(-total_weight // scale)

    # Packed gains: byte j of `packed` is subset j's uncovered count.
    # incidence[e] has a 1 in the byte of every subset containing e, so
    # covering elements updates all gains with one integer subtraction.
    incidence = [0] * n
    packed0 = 0
    for j, s in enumerate(sets):
        packed0 |= s.bit_count() << (8 * j)
        m = s
        while m:
            b = m & -m
            incidence[b.bit_length() - 1] |= 1 << (8 * j)
            m ^= b
    field_mask0 = (1 << (8 * count)) - 1

    # Greedy upper bound, reading gains straight out of the packed word.
    uncovered = full
    upper = 0
    packed = packed0
    field_mask = field_mask0
    while uncovered:
        gains = packed.to_bytes(count, "little")
        j = gains.index(max(gains))
        upper += 1
        new = sets[j] & uncovered
        uncovered &= ~sets[j]
        delta = 0
        m = new
        while m:
            b = m & -m
            delta += incidence[b.bit_length() - 1]
            m ^= b
        field_mask &= ~(0xFF << (8 * j))
        packed = (packed - (delta & field_mask)) & field_mask
    if upper - lower >= 2 and n >= 30:
        # Beam search for a cover smaller than the greedy one: states are
        # uncovered masks, expanded over the subsets covering the rarest
        # uncovered element, keeping the 40 states with fewest uncovered
        # elements per depth.  Only depths below `upper` are explored.
        states = {full}
        for depth in range(1, upper):
            nxt = set()
            found = False
            for uncovered in states:
                e = (uncovered & -uncovered).bit_length() - 1
                for j in containing[e]:
                    rest = uncovered & ~sets[j]
                    if not rest:
                        found = True
                        break
                    nxt.add(rest)
                if found:
                    break
            if found:
                upper = depth
                break
            if len(nxt) > 40:
                nxt = set(sorted(nxt, key=int.bit_count)[:40])
            # (ties keep set order, which is deterministic for int masks)
            states = nxt
    if lower >= upper:
        return forced + upper

    candidates = [sorted(c, key=lambda j: -sets[j].bit_count())
                  for c in containing]
    candidate_mask = [0] * n
    for e in range(n):
        mask = 0
        for j in containing[e]:
            mask |= BIT[j]
        candidate_mask[e] = mask
    # conflict[e]: elements sharing some subset with e.  A greedy scan
    # picking uncovered elements outside earlier conflicts yields a
    # packing: those elements need pairwise distinct subsets.
    conflict = []
    for e in range(n):
        mask = 0
        for j in containing[e]:
            mask |= sets[j]
        conflict.append(mask)

    failed = {}

    def search(uncovered, banned, room, weight_left, packed, field_mask):
        if not uncovered:
            return True
        if room == 0 or weight_left > room * scale:
            return False
        if room == 1:
            e = (uncovered & -uncovered).bit_length() - 1
            for j in candidates[e]:
                if not banned >> j & 1 and sets[j] & uncovered == uncovered:
                    return True
            return False
        gains = packed.to_bytes(count, "little")
        # Gain bound: the room largest gains must cover the remainder.
        # Counting byte values from the top avoids sorting all gains.
        need = uncovered.bit_count()
        total = 0
        places = room
        for value in range(max(gains), 0, -1):
            here = gains.count(value)
            if here >= places:
                total += places * value
                break
            total += here * value
            places -= here
            if total >= need:
                break
        if total < need:
            return False
        # Packing bound.
        m = uncovered
        packing = 0
        while m:
            e = (m & -m).bit_length() - 1
            packing += 1
            if packing > room:
                return False
            m &= ~conflict[e]
        if room >= 6:
            key = (uncovered, banned)
            if failed.get(key, -1) >= room:
                return False
        else:
            key = None
        # Branch on the most constrained of the four rarest uncovered
        # elements (fewest unbanned covering subsets).
        m = uncovered
        branch_element = -1
        branch_options = 1 << 30
        seen = 0
        while m and seen < 4:
            b = m & -m
            e = b.bit_length() - 1
            m ^= b
            seen += 1
            options = (candidate_mask[e] & ~banned).bit_count()
            if options < branch_options:
                branch_options = options
                branch_element = e
                if options <= 1:
                    break
        if branch_options == 0:
            return False
        ordered = sorted(candidates[branch_element],
                         key=gains.__getitem__, reverse=True)
        banned_so_far = banned
        packed_so_far = packed
        mask_so_far = field_mask
        best_new = None
        for j in ordered:
            bit = BIT[j]
            if banned_so_far & bit:
                continue
            s = sets[j]
            new = s & uncovered
            if best_new is None:
                best_new = new
            elif new | best_new == best_new:
                # Dominated by the first candidate: any cover using this
                # subset can swap in the first candidate (or drop this
                # one if both are used), so only ban it and move on.
                banned_so_far |= bit
                mask_so_far &= ~(0xFF << (8 * j))
                packed_so_far &= mask_so_far
                continue
            weight_next = weight_left
            delta = 0
            m = new
            while m:
                b = m & -m
                e = b.bit_length() - 1
                weight_next -= weight[e]
                delta += incidence[e]
                m ^= b
            if search(uncovered & ~s, banned_so_far, room - 1,
                      weight_next, packed_so_far - (delta & mask_so_far),
                      mask_so_far):
                return True
            banned_so_far |= bit
            mask_so_far &= ~(0xFF << (8 * j))
            packed_so_far &= mask_so_far
        if key is not None and failed.get(key, -1) < room:
            failed[key] = room
        return False

    for k in range(lower, upper):
        if search(full, 0, k, total_weight, packed0, field_mask0):
            return forced + k
    return forced + upper


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
    names.sort()
    name = names[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    answers = []
    index = 0
    batches = numbers[index]
    index += 1
    bit = BIT
    for _ in range(batches):
        universe_size = numbers[index]
        subset_count = numbers[index + 1]
        index += 2
        subsets = []
        for _ in range(subset_count):
            size = numbers[index]
            index += 1
            mask = 0
            for e in numbers[index:index + size]:
                mask |= bit[e]
            index += size
            subsets.append(mask)
        answers.append(str(_solve_one(universe_size, subsets)))
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "wb") as handle:
        handle.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
