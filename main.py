import os
import sys


def solve_one(U, masks):
    full = (1 << U) - 1
    union = 0
    uniq = set()
    for s in masks:
        if s:
            uniq.add(s)
            union |= s
    if union != full:
        return -1
    if full in uniq:
        return 1
    masks = sorted(uniq, key=lambda s: -s.bit_count())
    sizes = [s.bit_count() for s in masks]
    # Drop dominated subsets (a proper subset of another never helps).
    # Equal-size sets can dominate only if identical, already deduped.
    if sizes[-1] < sizes[0]:
        kept = []
        kept_sizes = []
        for s, sz in zip(masks, sizes):
            dominated = False
            for k, ksz in zip(kept, kept_sizes):
                if ksz == sz:
                    break
                if not (s & ~k):
                    dominated = True
                    break
            if not dominated:
                kept.append(s)
                kept_sizes.append(sz)
        masks = kept
        sizes = kept_sizes

    by_elem = [[] for _ in range(U)]
    conflict = [0] * U
    for s in masks:  # largest first, so by_elem lists come out sorted
        m = s
        while m:
            b = m & -m
            e = b.bit_length() - 1
            by_elem[e].append(s)
            conflict[e] |= s
            m ^= b
    degree = [len(x) for x in by_elem]

    # Greedy upper bound.
    unc = full
    ub = 0
    while unc:
        best_gain = -1
        best_s = 0
        for s in masks:
            g = (s & unc).bit_count()
            if g > best_gain:
                best_gain = g
                best_s = s
        unc &= ~best_s
        ub += 1

    # Size lower bound table: fewest largest subsets whose sizes reach pop.
    cum = [0]
    for sz in sizes:
        cum.append(cum[-1] + sz)
    lb_by_pop = [0] * (U + 1)
    r = 0
    for pop in range(1, U + 1):
        while cum[r] < pop:
            r += 1
        lb_by_pop[pop] = r
    lb = lb_by_pop[U]
    if lb >= ub:
        return ub

    # Packing bound data: elements in increasing degree order; a greedy
    # maximal set of uncovered elements no two sharing a subset needs
    # that many distinct subsets.
    pack_order = sorted(range(U), key=degree.__getitem__)
    pack_bits = [1 << e for e in pack_order]
    pack_conflict = [conflict[e] for e in pack_order]

    failed = {}

    def dfs(unc, r):
        if not unc:
            return True
        pop = unc.bit_count()
        if r == 0 or lb_by_pop[pop] > r:
            return False
        prev = failed.get(unc)
        if prev is not None and prev >= r:
            return False
        # Packing lower bound.
        avail = unc
        cnt = 0
        for bit, conf in zip(pack_bits, pack_conflict):
            if avail & bit:
                cnt += 1
                if cnt > r:
                    return False
                avail &= ~conf
                if not avail:
                    break
        # Coverage lower bound: even the r subsets covering the most
        # uncovered elements must reach all of them.  Only worth its
        # cost when the size bound is already nearly tight.
        if lb_by_pop[pop] >= r - 1:
            gains = sorted(((s & unc).bit_count() for s in masks),
                           reverse=True)
            if sum(gains[:r]) < pop:
                return False
        # Branch on the uncovered element covered by fewest subsets.
        best_e = -1
        best_d = 1000
        m = unc
        while m:
            b = m & -m
            e = b.bit_length() - 1
            d = degree[e]
            if d < best_d:
                best_d = d
                best_e = e
                if d <= 2:
                    break
            m ^= b
        # Candidate subsets, largest gain first, dropping any whose
        # uncovered part is contained in another candidate's.
        cands = []
        for s in by_elem[best_e]:
            eff = s & unc
            cands.append((eff.bit_count(), s, eff))
        cands.sort(key=lambda x: -x[0])
        kept_eff = []
        for _, s, eff in cands:
            dominated = False
            for k in kept_eff:
                if not (eff & ~k):
                    dominated = True
                    break
            if dominated:
                continue
            kept_eff.append(eff)
            if dfs(unc & ~s, r - 1):
                return True
        if prev is None or r > prev:
            failed[unc] = r
        return False

    for r in range(lb, ub):
        if dfs(full, r):
            return r
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_path = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name), "rb") as f:
                data = f.read()
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            break
    if data is None:
        data = sys.stdin.buffer.read()

    nums = list(map(int, data.split()))
    if not nums:
        return
    t = nums[0]
    pos = 1
    answers = []
    for _ in range(t):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            s = 0
            for e in nums[pos:pos + k]:
                s |= 1 << e
            pos += k
            masks.append(s)
        answers.append(str(solve_one(U, masks)))
    text = "\n".join(answers) + "\n"
    if out_path is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
