
import sys, json, time
import numpy as np

sys.setrecursionlimit(20000)


def greedy_dfs(S, positions, leg, blocks, cur, t, ex_left, visited, time_limit, K, small):
   
    P = S.P
    t_end = time.time() + time_limit
    visited = set(visited)
    legs = []
    total = sum(len(b) for b in blocks)
    st = {"best": 0}

    def candidates():
        for nodes in blocks:
            rem = [k for k in nodes if k not in visited]
            if rem:
                return rem
        return []

    def try_cands(cands, cur, t, ex_left):
        out = []
        for j in cands:
            cross = bool(small[cur] != small[j])
            if cross and ex_left <= 0:
                continue
            m = leg(S, cur, j, t, P["dvex"] if cross else P["dv"])
            if m:
                out.append(m)
        return out

    def moves(cur, t, ex_left):
        cands = candidates()
        rest = []
        if K and len(cands) > K:
            idx = np.array(cands)
            p_cur = positions(S.orb, np.array([cur]), t, P["t0"])[0]
            d = np.linalg.norm(positions(S.orb, idx, t, P["t0"]) - p_cur, axis=1)
            order = np.argsort(d)
            cands = [int(idx[k]) for k in order[:K]]
            rest = [int(idx[k]) for k in order[K:]]
        out = try_cands(cands, cur, t, ex_left)
        while not out and rest:
            cands, rest = rest[:K], rest[K:]
            out = try_cands(cands, cur, t, ex_left)
        out.sort(key=lambda m: m[0])
        return out[:1]

    def rec(cur, t, ex_left):
        if len(legs) > st["best"]:
            st["best"] = len(legs)
            if len(legs) % 20 == 0 or len(legs) == total:
                print(f"    thellësia {len(legs)}/{total}  t={t:.2f}", flush=True)
        if len(legs) == total:
            return True
        if time.time() > t_end:
            return False
        for m in moves(cur, t, ex_left):
            arr, j, td, tof, d = m
            used = 1 if d > P["dv"] + 1e-9 else 0
            legs.append(m); visited.add(j)
            if rec(j, arr, ex_left - used):
                return True
            legs.pop(); visited.discard(j)
            if time.time() > t_end:
                return False
        return False

    return list(legs) if rec(cur, t, ex_left) else None


def main():
    from kttsp_solver import Solver
    from kttsp_solver5 import leg, BIG
    from kttsp_block import build_blocks
    from kttsp_large import positions
    from improve_ladder import dp_segment

    inst, solfile, outfile = sys.argv[1], sys.argv[2], sys.argv[3]
    minutes = float(sys.argv[4]) if len(sys.argv) > 4 else 30.0
    K = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    TL = minutes * 60

    S = Solver(inst)
    N, P = S.N, S.P
    small = S.orb[:, 0] <= BIG
    x = json.load(open(solfile))["x"]
    ts, tofs = list(x[:N - 1]), list(x[N - 1:2 * N - 2])
    order = [int(v) for v in x[2 * N - 2:]]
    f_old = ts[-1] + tofs[-1]
    print(f"f fillestar = {f_old:.3f} d", flush=True)

    g, l1, l2, _ = build_blocks(S.orb)
    pos = {n: i for i, n in enumerate(order)}
    p1 = max(pos[n] for n in l1)
    prefix = order[:p1 + 1]
    want = set(g["eq_small"]) | set(g["eq_large"]) | set(l1)
    if set(prefix) != want:
        print("Prefiksi deri te shkalla 1 nuk është eq_small+eq_large+shkalla1 (plan tjetër?). Ndalem.")
        return
    arrivals = [P["t0"]] + [ts[k] + tofs[k] for k in range(N - 1)]
    cur, t = order[p1], arrivals[p1]
    print(f"prefiksi: {len(prefix)} domate, mbaron te {cur} në t={t:.2f} d", flush=True)

    legs = []                                      # kalimet e reja (arr, j, td, tof, d)
    used = sum(1 for k in range(p1)
               if S.dv(order[k], order[k + 1], ts[k], tofs[k]) > P["dv"] + 1e-9)
    visited = set(prefix)

    # ---- 1) po_large, po_small
    print("\nFAZA 1: po_large + po_small", flush=True)
    r = greedy_dfs(S, positions, leg, [g["po_large"], g["po_small"]], cur, t,
                   P["E"] - used, visited, TL, K, small)
    if r is None:
        print("Faza 1 nuk mbaroi brenda kufirit të kohës."); return
    legs += r
    cur, t = legs[-1][1], legs[-1][0]
    visited |= {m[1] for m in r}
    print(f"  po blloqet mbaruan në t={t:.2f} d", flush=True)

    # ---- 2) shkalla 2 me DP
    print("\nFAZA 2: shkalla 2 (DP)", flush=True)

    def legfn(c, j, tt):
        lim = P["dvex"] if small[c] != small[j] else P["dv"]
        return leg(S, c, j, tt, lim)

    def log(step, total, nstates, best_t):
        if step % 8 == 0 or step == total:
            print(f"  shtresa {step}/{total}: {nstates} gjendje, koha {best_t:.2f}", flush=True)

    res = dp_segment(legfn, cur, t, list(l2), None, None, window=2, log=log)
    if res is None:
        print("DP për shkallën 2 nuk gjeti rrugë."); return
    path2, tot2, dp_legs = res
    legs += list(dp_legs)
    cur, t = path2[-1], tot2
    visited |= set(path2)
    print(f"  shkalla 2 mbaroi në t={t:.2f} d", flush=True)

    # ---- 3) re_large, re_small
    used += sum(1 for m in legs if m[4] > P["dv"] + 1e-9)
    print("\nFAZA 3: re_large + re_small", flush=True)
    r = greedy_dfs(S, positions, leg, [g["re_large"], g["re_small"]], cur, t,
                   P["E"] - used, visited, TL, K, small)
    if r is None:
        print("Faza 3 nuk mbaroi brenda kufirit të kohës."); return
    legs += r
    print(f"  mbaroi në t={legs[-1][0]:.3f} d", flush=True)

    new_order = prefix + [m[1] for m in legs]
    new_ts = ts[:p1] + [m[2] for m in legs]
    new_tofs = tofs[:p1] + [m[3] for m in legs]
    x_new = new_ts + new_tofs + new_order
    ok, ex, f_new = S.verify(x_new)
    print(f"\nf i ri = {f_new:.3f} d, valid={ok}, përjashtime={ex} (i vjetri {f_old:.3f})")
    if ok and f_new < f_old:
        json.dump({"x": [float(v) for v in new_ts + new_tofs] + [int(v) for v in new_order],
                   "f": f_new}, open(outfile, "w"))
        print(f"ruajtur {outfile}")
    else:
        print("nuk ruhet (jo valid ose jo më i mirë).")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)
    main()