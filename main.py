"""Exact minimum set cover solver.

Reads T cases from stdin. Each case: U M, then M lines "k idx..." giving
the subsets of {0..U-1}. Prints, per case, the minimum number of subsets
whose union is the whole universe, or -1 if no cover exists.

Method: bitmask branch and bound. Preprocessing drops duplicate/dominated
subsets, forces essential elements and removes redundant elements.
Branching picks the uncovered element contained in the fewest subsets,
prunes dominated branch candidates, and removes elements common to every
candidate. Lower bounds are a top-sizes coverage bound, a packing bound
and an effective top-sizes bound; the upper bound comes from greedy plus
seeded randomized greedy restarts. Uncovered masks are memoized with the
best depth seen. Only provably optimal answers are returned.
"""

import sys
from itertools import repeat
from operator import add, and_

BITS = [1 << i for i in range(64)]


def solve_one(u, raw):
    full = (1 << u) - 1
    sets = []
    seen = set()
    union = 0
    for s in raw:
        union |= s
        if s and s not in seen:
            seen.add(s)
            sets.append(s)
    if union != full:
        return -1

    forced = 0
    mask = full
    # Reduction loop: dominated subsets, essential elements, redundant
    # elements (covered by every subset covering some other element).
    while True:
        eff = []
        seen = set()
        for s in sets:
            e = s & mask
            if e and e not in seen:
                seen.add(e)
                eff.append(e)
        if not eff:
            break
        eff.sort(key=int.bit_count, reverse=True)
        keep = []
        for e in eff:
            for k in keep:
                if e & ~k == 0:
                    break
            else:
                keep.append(e)
        sets = keep

        deg = [0] * u
        for s in sets:
            m = s
            while m:
                b = m & -m
                deg[b.bit_length() - 1] += 1
                m ^= b
        ess = None
        mm = mask
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            mm ^= b
            if deg[e] == 0:
                return -1
            if deg[e] == 1:
                for s in sets:
                    if s >> e & 1:
                        ess = s
                        break
                break
        if ess is not None:
            forced += 1
            mask &= ~ess
            if mask == 0:
                return forced
            continue

        inter = [full] * u
        for s in sets:
            m = s
            while m:
                b = m & -m
                inter[b.bit_length() - 1] &= s
                m ^= b
        # Remove redundant elements one at a time: e must stay obligated
        # while its extra elements are dropped, otherwise mutually
        # redundant elements could all vanish and lose the obligation.
        new_mask = mask
        mm = mask
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            mm ^= b
            if new_mask & b:
                extra = inter[e] & new_mask & ~b
                if extra:
                    new_mask &= ~extra
        if new_mask != mask:
            mask = new_mask
            if mask == 0:
                return forced
            continue
        break

    if mask == 0:
        return forced


    # Relabel mask elements so low bits are the rarest elements: branch
    # element and packing steps then just take the lowest set bit.
    deg0 = [0] * u
    for s0 in sets:
        mm = s0
        while mm:
            b = mm & -mm
            deg0[b.bit_length() - 1] += 1
            mm ^= b
    order = sorted((e for e in range(u) if mask >> e & 1),
                   key=lambda e: deg0[e])
    newbit = [0] * u
    for i, e in enumerate(order):
        newbit[e] = 1 << i
    new_sets = []
    for s0 in sets:
        t = 0
        mm = s0 & mask
        while mm:
            b = mm & -mm
            t |= newbit[b.bit_length() - 1]
            mm ^= b
        new_sets.append(t)
    sets = new_sets
    u = len(order)
    mask = (1 << u) - 1

    sets.sort(key=int.bit_count, reverse=True)
    pop0 = mask.bit_count()
    sizes = [s.bit_count() for s in sets]  # sets sorted descending
    prefix = [0]
    for sz in sizes:
        prefix.append(prefix[-1] + sz)
    # lb_table[pop] = smallest k with sum of k largest subset sizes >= pop
    lb_table = [0] * (pop0 + 1)
    k = 0
    for pop in range(pop0 + 1):
        while prefix[k] < pop:
            k += 1
        lb_table[pop] = k

    elem_sets = [[] for _ in range(u)]
    elem_union = [0] * u
    deg = [0] * u
    for s in sets:
        m = s
        while m:
            b = m & -m
            e = b.bit_length() - 1
            m ^= b
            elem_sets[e].append(s)
            elem_union[e] |= s
            deg[e] += 1

    def packing_lb(m, cap):
        cnt = 0
        rem = m
        while rem:
            e = (rem & -rem).bit_length() - 1
            cnt += 1
            if cnt >= cap:
                return cnt
            rem &= ~elem_union[e]
        return cnt

    def greedy(m, mult=None, limit=10 ** 9):
        cnt = 0
        while m:
            if cnt + lb_table[m.bit_count()] >= limit:
                return limit
            counts = list(map(int.bit_count, map(and_, sets, repeat(m))))
            if mult is None:
                c = max(counts)
                m &= ~sets[counts.index(c)]
            else:
                scores = list(map(add, counts, mult))
                m &= ~sets[scores.index(max(scores))]
            cnt += 1
        return cnt

    best = greedy(mask)
    lb = lb_table[pop0]
    plb = packing_lb(mask, best)
    if plb > lb:
        lb = plb
    if lb >= best:
        return forced + best

    from random import Random

    rng = Random(12345)
    for _ri in range(12):
        if _ri >= 4 and best - lb <= 3:
            break
        v = greedy(mask, [0.8 * rng.random() for _ in sets], best)
        if v < best:
            best = v
            if best <= lb:
                return forced + best

    memo = {}
    maxsz = sizes[0]

    def dfs(m, depth):
        nonlocal best
        if m == 0:
            if depth < best:
                best = depth
            return
        if depth + 1 >= best:
            return
        prev = memo.get(m)
        if prev is not None and prev <= depth:
            return
        memo[m] = depth
        pop = m.bit_count()
        r = best - depth  # a cover in <= r - 1 subsets would improve best
        slb = lb_table[pop]
        if slb >= r:
            return
        if packing_lb(m, r) >= r:
            return
        if slb >= r - 1:
            # Effective top-sizes bound: even the r-1 subsets covering the
            # most still-uncovered elements cannot cover pop elements.
            cs = bytes(map(int.bit_count, map(and_, sets, repeat(m))))
            need = r - 1
            tot = 0
            v = maxsz if maxsz < pop else pop
            while need and v:
                c = cs.count(v)
                if c >= need:
                    tot += need * v
                    need = 0
                    break
                tot += c * v
                need -= c
                v -= 1
            if tot < pop:
                return
        # Branch on the uncovered element in the fewest subsets (lowest
        # set bit after relabeling).
        eb = m & -m
        e = eb.bit_length() - 1
        cands = sorted(set(map(and_, elem_sets[e], repeat(m))),
                       key=int.bit_count, reverse=True)
        keep = []
        for c in cands:
            for kk in keep:
                if c & ~kk == 0:
                    break
            else:
                keep.append(c)
        # Every candidate covers `inter`, so its other elements are free.
        inter = keep[0]
        for c in keep[1:]:
            inter &= c
        extra = inter & ~eb
        m2 = m & ~extra if extra else m
        for c in keep:
            nm = m2 & ~c
            if nm == 0:
                if depth + 1 < best:
                    best = depth + 1
                return
            if depth + 1 + lb_table[nm.bit_count()] >= best:
                break  # candidates shrink, so later ones cannot help either
            dfs(nm, depth + 1)
            if depth + 1 >= best:
                return

    dfs(mask, 0)
    return forced + best


def main():
    nums = list(map(int, sys.stdin.buffer.read().split()))
    if not nums:
        return
    pos = 1
    out = []
    bits = BITS
    for _ in range(nums[0]):
        u = nums[pos]
        m = nums[pos + 1]
        pos += 2
        raw = []
        for _ in range(m):
            k = nums[pos]
            pos += 1
            s = 0
            for j in range(pos, pos + k):
                s |= bits[nums[j]]
            pos += k
            raw.append(s)
        out.append(str(solve_one(u, raw)))
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
