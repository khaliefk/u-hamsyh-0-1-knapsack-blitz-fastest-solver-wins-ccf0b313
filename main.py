"""Exact 0/1 knapsack solver.

Reads the batch of cases from /input/<id>.in and writes one answer per
case to /output/<id>.out.  Every case meets at least one of four bounds
(capacity DP, value DP, meet in the middle for n <= 30, or every usable
item fits), so the solver picks the cheapest exact method per case.
"""

from bisect import bisect_right
from operator import itemgetter
from os import environ, listdir

_first = itemgetter(0)
_second = itemgetter(1)


def group_by_weight(items, W):
    # For one weight only the best values that could ever fit together
    # (at most W // w of them) can matter.
    groups = {}
    for w, v in items:
        g = groups.get(w)
        if g is None:
            groups[w] = [v]
        else:
            g.append(v)
    flat = []
    for w, g in groups.items():
        k = W // w
        if len(g) > k:
            g.sort(reverse=True)
            del g[k:]
        flat += [(w, v) for v in g]
    return flat


def dp_capacity(flat, W):
    dp = [0] * (W + 1)
    for w, v in flat:
        dp[w:] = [a if a >= b + v else b + v for a, b in zip(dp[w:], dp)]
    return dp[W]


def pareto(flat, W, cap_cost):
    # Nondominated (weight, value) frontier, merged item by item.
    # Items arrive heaviest first, which keeps the frontier small.
    # Returns None when the projected merge work stops beating the
    # capacity DP, so the caller can fall back to it.
    ws = [0]
    vs = [0]
    work = 0
    total = len(flat)
    for idx in range(total):
        w, v = flat[idx]
        shifted = [(x + w, y + v) for x, y in zip(ws, vs) if x + w <= W]
        if not shifted:
            continue
        la = len(ws)
        lb = len(shifted)
        work += la + lb
        if cap_cost is not None:
            remaining = total - idx - 1
            if remaining and work + (la + lb) * remaining * 3 // 2 > cap_cost // 3:
                return None
        nws = []
        nvs = []
        apw = nws.append
        apv = nvs.append
        i = j = 0
        best = -1
        while i < la or j < lb:
            if j >= lb or (i < la and ws[i] < shifted[j][0]):
                cw, cv = ws[i], vs[i]
                i += 1
            elif i >= la or shifted[j][0] < ws[i]:
                cw, cv = shifted[j]
                j += 1
            else:  # equal weights: keep the larger value, drop the other
                cw = ws[i]
                cv = vs[i] if vs[i] >= shifted[j][1] else shifted[j][1]
                i += 1
                j += 1
            if cv > best:
                apw(cw)
                apv(cv)
                best = cv
        ws, vs = nws, nvs
    return vs[-1]


def group_by_value(items, W):
    # For one value only the lightest items whose combined weight still
    # fits can matter.  Returns (groups, flat, total_v): groups is a
    # list of (value, prefix_weights) with prefix_weights[k] the weight
    # of the k lightest items of that value.
    raw = {}
    for w, v in items:
        g = raw.get(v)
        if g is None:
            raw[v] = [w]
        else:
            g.append(w)
    groups = []
    flat = []
    total_v = 0
    for v in sorted(raw):
        g = raw[v]
        g.sort()
        prefix = [0]
        acc = 0
        for w in g:
            acc += w
            if acc > W:
                break
            prefix.append(acc)
            flat.append((w, v))
        if len(prefix) > 1:
            groups.append((v, prefix))
            total_v += v * (len(prefix) - 1)
    return groups, flat, total_v


def dp_value_zip(flat, W, total_v):
    INF = W + 1
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    cur = 0  # largest value reachable with the items processed so far
    for w, v in flat:
        m = cur if cur <= total_v - v else total_v - v
        dp[v:v + m + 1] = [a if a <= b + w else b + w for a, b in zip(dp[v:v + m + 1], dp[:m + 1])]
        cur += v
        if cur > total_v:
            cur = total_v
    ans = total_v
    while dp[ans] > W:
        ans -= 1
    return ans


def dp_value_dc(groups, W, total_v):
    # Per value group the transition is a min-plus convolution of the
    # DP row with the group's prefix weights.  Prefix weights are
    # convex (items sorted lightest first), so the argmin is monotone
    # and divide-and-conquer optimization applies per residue class.
    INF = W + 1
    dp = [INF] * (total_v + 1)
    dp[0] = 0
    cur = 0
    for v, prefix in groups:
        m = len(prefix) - 1
        new_cur = cur + v * m
        if new_cur > total_v:
            new_cur = total_v
        ndp = dp[:]
        residues = v if v <= cur else cur + 1
        for r in range(residues):
            qmax = (new_cur - r) // v
            jmax = (cur - r) // v

            def solve(qlo, qhi, jlo, jhi, r=r, qmax=qmax, jmax=jmax):
                if qlo > qhi:
                    return
                qmid = (qlo + qhi) // 2
                lo = qmid - m
                if lo < jlo:
                    lo = jlo
                hi = qmid
                if hi > jhi:
                    hi = jhi
                best = None
                bestj = lo
                t = r + qmid * v
                for j in range(lo, hi + 1):
                    cand = dp[r + j * v] + prefix[qmid - j]
                    if best is None or cand < best:
                        best = cand
                        bestj = j
                if best is not None and best < ndp[t]:
                    ndp[t] = best
                solve(qlo, qmid - 1, jlo, bestj)
                solve(qmid + 1, qhi, bestj, jhi)

            solve(0, qmax, 0, jmax)
        dp = ndp
        cur = new_cur
    ans = total_v
    while dp[ans] > W:
        ans -= 1
    return ans


def solve_value(items, W):
    groups, flat, total_v = group_by_value(items, W)
    if len(groups) * 6 <= len(flat) and len(groups) <= 64:
        return dp_value_dc(groups, W, total_v)
    return dp_value_zip(flat, W, total_v)


def enumerate_subsets(half, W):
    subs = [(0, 0)]
    for w, v in half:
        subs += [(sw + w, sv + v) for sw, sv in subs if sw + w <= W]
    return subs


def solve_mitm(items, W):
    n = len(items)
    half = n // 2
    left = enumerate_subsets(items[:half], W)
    right = enumerate_subsets(items[half:], W)
    right.sort()
    weights = []
    values = []
    best_v = -1
    for w, v in right:
        if v > best_v:
            weights.append(w)
            values.append(v)
            best_v = v
    ans = 0
    for w, v in left:
        cand = v + values[bisect_right(weights, W - w) - 1]
        if cand > ans:
            ans = cand
    return ans


def solve_case(items, W):
    # items: usable items only (weight <= W, value > 0)
    if not items:
        return 0
    total_w = sum(map(_first, items))
    total_v = sum(map(_second, items))
    if total_w <= W:
        return total_v
    n = len(items)
    cap_cost = n * W
    val_cost = n * total_v
    best_dp = cap_cost if cap_cost <= val_cost else val_cost
    if n <= 30 and ((1 << ((n + 1) // 2)) * 8 <= best_dp or best_dp > 2000000):
        return solve_mitm(items, W)
    if best_dp > 4000000:
        # Outside the four bounds: the frontier is the only method
        # whose memory does not scale with W or the total value.
        return pareto(sorted(items, reverse=True), W, None)
    if val_cost <= cap_cost:
        return solve_value(items, W)
    flat = group_by_weight(items, W)
    flat.sort(reverse=True)
    ans = pareto(flat, W, cap_cost)
    if ans is None:
        return dp_capacity(flat, W)
    return ans


def main():
    # The sandbox sets MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR to the
    # mounts' paths ("/input" and "/output" in a container, the host
    # directories under the local process driver).
    input_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = listdir(input_dir)
    name = names[0]
    for x in names:
        if x.endswith(".in"):
            name = x
            break
    with open(input_dir + "/" + name, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    out = []
    idx = 1
    for _ in range(nums[0]):
        n_items = nums[idx]
        W = nums[idx + 1]
        idx += 2
        end = idx + 2 * n_items
        items = [
            (nums[i], nums[i + 1])
            for i in range(idx, end, 2)
            if nums[i] <= W and nums[i + 1] > 0
        ]
        idx = end
        out.append(str(solve_case(items, W)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(output_dir + "/" + out_name, "wb") as f:
        f.write(("\n".join(out) + "\n").encode())


main()
