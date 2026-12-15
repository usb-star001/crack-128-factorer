import sys, os, zlib
from binascii import a2b_base64
from math import gcd, isqrt
from array import array

# Embedded factor table (base64): zlib-compressed primes below 1e6 as a
# uint32 array, then per chunk (bounds 1e3/1e4/1e5/3e5/1e6) the chunk
# primorial and every 256-prime block primorial, all length-prefixed.
# Generated in-session by a sieve + product-tree script; decoded at import
# in ~4 ms so the entry ships as source text only.
def _load_data():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "table_data.txt"), "rb") as fh:
        return a2b_base64(fh.read())

_DATA = _load_data()


def _build_table():
    data = _DATA
    plen = int.from_bytes(data[0:4], "big")
    primes = array("I")
    primes.frombytes(zlib.decompress(data[4:4 + plen]))
    off = 4 + plen
    chunks = []
    while off < len(data):
        bound = int.from_bytes(data[off:off + 4], "big")
        idx = int.from_bytes(data[off + 4:off + 8], "big")
        j = int.from_bytes(data[off + 8:off + 12], "big")
        pl = int.from_bytes(data[off + 12:off + 16], "big")
        off += 16
        P = int.from_bytes(data[off:off + pl], "big")
        off += pl
        nb = int.from_bytes(data[off:off + 4], "big")
        off += 4
        blocks = []
        for bi in range(nb):
            blen = int.from_bytes(data[off:off + 4], "big")
            off += 4
            bp = int.from_bytes(data[off:off + blen], "big")
            off += blen
            s = idx + bi * 256
            blocks.append((bp, primes[s:min(s + 256, j)]))
        chunks.append([bound, P, idx, j, blocks])
    return primes, chunks

PRIMES, CHUNKS = _build_table()

def _blocks(chunk):
    return chunk[4]

def _extract(m, g, chunk, out):
    # g = gcd(m, chunk primorial) > 1; divide this chunk's primes out of m
    lo = PRIMES[chunk[2]]
    if g < lo * lo:
        p = g
        while m % p == 0:
            out.append(p)
            m //= p
        return m
    for bp, grp in _blocks(chunk):
        if g == 1:
            break
        if g < grp[0] * grp[0]:
            # remaining g is a single prime of this chunk
            p = g
            while m % p == 0:
                out.append(p)
                m //= p
            return m
        gg = gcd(g, bp)
        if gg > 1:
            for p in grp:
                if gg % p == 0:
                    while m % p == 0:
                        out.append(p)
                        m //= p
                    gg //= p
                    g //= p
                    if gg == 1:
                        break
    return m

def _remainders(P, ms):
    # returns [P % m for m in ms] via product/remainder tree
    tree = [ms]
    while len(tree[-1]) > 1:
        lvl = tree[-1]
        nxt = [lvl[i] * lvl[i + 1] for i in range(0, len(lvl) - 1, 2)]
        if len(lvl) % 2:
            nxt.append(lvl[-1])
        tree.append(nxt)
    rems = [P % tree[-1][0]]
    for lvl in reversed(tree[:-1]):
        rems = [rems[i // 2] % v for i, v in enumerate(lvl)]
    return rems

_MR_SMALL = (2, 3, 5, 7, 11)  # deterministic below 2,152,302,898,747

def _jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            r = n % 8
            if r == 3 or r == 5:
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0

def _lucas_uv(P, Q, k, n):
    # (U_k, V_k, Q^k) mod n for Lucas sequences with parameters P, Q
    U = 1
    V = P % n
    Qk = Q % n
    D = P * P - 4 * Q
    for bit in bin(k)[3:]:
        U = (U * V) % n
        V = (V * V - 2 * Qk) % n
        Qk = (Qk * Qk) % n
        if bit == "1":
            U2 = P * U + V
            V2 = D * U + P * V
            if U2 % 2:
                U2 += n
            if V2 % 2:
                V2 += n
            U = (U2 // 2) % n
            V = (V2 // 2) % n
            Qk = (Qk * Q) % n
    return U, V, Qk

def _psw(n):
    # Baillie-PSW: strong MR base 2 + strong Lucas (Selfridge).
    # Proven deterministic for all n < 2^64.
    r = isqrt(n)
    if r * r == n:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    D = 5
    while True:
        j = _jacobi(D, n)
        if j == -1:
            break
        if j == 0:
            return False
        D = -(D + 2) if D > 0 else -(D - 2)
    P = 1
    Q = (1 - D) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    U, V, Qk = _lucas_uv(P, Q, d, n)
    if U == 0 or V == 0:
        return True
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = (Qk * Qk) % n
        if V == 0:
            return True
    return False

_PRIME_CACHE = {}

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    cached = _PRIME_CACHE.get(n)
    if cached is not None:
        return cached
    if n >= 2152302898747:
        result = _psw(n)
        if len(_PRIME_CACHE) < 8192:
            _PRIME_CACHE[n] = result
        return result
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_SMALL:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def _iroot(n, k):
    r = int(round(n ** (1.0 / k)))
    if r < 1:
        r = 1
    while pow(r + 1, k) <= n:
        r += 1
    while pow(r, k) > n:
        r -= 1
    return r

_POW_EXPS = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)

def _higher_power(n):
    for k in _POW_EXPS:
        if (1 << k) > n:
            break
        r = _iroot(n, k)
        if r > 1 and pow(r, k) == n:
            return (r, k)
    return None

def _backtrack(n, x, ys, c):
    g = 1
    steps = 0
    while g == 1:
        ys = (ys * ys + c) % n
        g = gcd(x - ys, n)
        steps += 1
        if steps > 200000:
            return None
    return g if g < n else None

def rho(n, y0=2, c=1):
    m = 512
    y = y0
    r = 1
    g = 1
    x = y0
    ys = y0
    while g == 1:
        x = y
        full = r // 8 * 8
        for _ in range(0, full, 8):
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
        for _ in range(r - full):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            mm = m if r - k > m else r - k
            full = mm // 4 * 4
            for _ in range(0, full, 4):
                y = (y * y + c) % n; q = q * (x - y)
                y = (y * y + c) % n; q = q * (x - y)
                y = (y * y + c) % n; q = q * (x - y)
                y = (y * y + c) % n; q = q * (x - y) % n
            for _ in range(mm - full):
                y = (y * y + c) % n; q = q * (x - y) % n
            g = gcd(q, n)
            k += mm
        r <<= 1
        if r > (1 << 24):
            return rho(n, 2, c + 1)
    if g == n:
        d = _backtrack(n, x, ys, c)
        if d is None:
            return rho(n, 2, c + 1)
        return d
    return g

_P1_E = None

def _p1_exponent():
    global _P1_E
    if _P1_E is None:
        E = 1
        for p in PRIMES:
            if p > 2000:
                break
            pe = p
            while pe * p <= 2000:
                pe *= p
            E *= pe
        _P1_E = E
    return _P1_E

def _p1_stage(values):
    # batched Pollard p-1 (stage 1, B=2000) over packs of 8 via CRT packing.
    # returns dict value -> proper factor for caught values
    E = _p1_exponent()
    res = {}
    for i in range(0, len(values), 4):
        pack = values[i:i + 4]
        M = 1
        for n in pack:
            M *= n
        a = pow(2, E, M)
        for n in pack:
            g = gcd(a % n - 1, n)
            if 1 < g < n:
                res[n] = g
            elif g == n:
                # both factors caught at once: retry with a smaller exponent
                g2 = gcd(pow(2, E // 1024, n) - 1, n)
                if 1 < g2 < n:
                    res[n] = g2
    return res

def _shared_splits(values):
    # pairwise-gcd pass: extract prime factors shared between residuals.
    # returns (splits, remaining) with remaining pairwise coprime.
    splits = {}
    remaining = []
    for v in values:
        v_split = False
        keep = []
        for u in remaining:
            g = gcd(v, u)
            if g == 1:
                keep.append(u)
                continue
            if g < v:
                splits[v] = g
                v_split = True
            if g < u:
                splits[u] = g
            elif g == u and u < v:
                splits[v] = u
                v_split = True
            if g == v and v < u:
                splits[u] = v
            if u not in splits:
                keep.append(u)
        remaining = keep
        if not v_split and v not in splits:
            remaining.append(v)
    return splits, remaining

def _pack_rho(values, K=4, c=1, m=128):
    # CRT-packed Pollard-Brent in fixed groups of K walks. Each group runs
    # its own Brent window (r from 1); finished walks leave the pack and
    # the pack shrinks. (Refilling slots mid-run would force fresh walks
    # to inherit the group's grown window and waste its advance steps.)
    # returns dict value -> proper factor
    res = {}
    vals = list(values)
    def setup(active, xs, ys):
        M = 1
        for n in active:
            M *= n
        coefs = []
        for n in active:
            Mi = M // n
            coefs.append(Mi * pow(Mi, -1, n) % M)
        X = sum(a * cf for a, cf in zip(xs, coefs)) % M
        Y = sum(a * cf for a, cf in zip(ys, coefs)) % M
        return M, X, Y
    for gi in range(0, len(vals), K):
        active = vals[gi:gi + K]
        M, X, Y = setup(active, [2] * len(active), [2] * len(active))
        r = 1
        while active:
            X = Y
            full = r // 8 * 8
            for _ in range(0, full, 8):
                Y = (Y * Y + c) % M; Y = (Y * Y + c) % M; Y = (Y * Y + c) % M; Y = (Y * Y + c) % M
                Y = (Y * Y + c) % M; Y = (Y * Y + c) % M; Y = (Y * Y + c) % M; Y = (Y * Y + c) % M
            for _ in range(r - full):
                Y = (Y * Y + c) % M
            k = 0
            while k < r and active:
                YS = Y
                Q = 1
                mm = m if r - k > m else r - k
                full = mm // 8 * 8
                for _ in range(0, full, 8):
                    Y = (Y * Y + c) % M; Q = Q * (X - Y); Y = (Y * Y + c) % M; Q = Q * (X - Y) % M
                    Y = (Y * Y + c) % M; Q = Q * (X - Y); Y = (Y * Y + c) % M; Q = Q * (X - Y) % M
                    Y = (Y * Y + c) % M; Q = Q * (X - Y); Y = (Y * Y + c) % M; Q = Q * (X - Y) % M
                    Y = (Y * Y + c) % M; Q = Q * (X - Y); Y = (Y * Y + c) % M; Q = Q * (X - Y) % M
                for _ in range(mm - full):
                    Y = (Y * Y + c) % M; Q = Q * (X - Y) % M
                G = gcd(Q, M)
                k += mm
                if G != 1:
                    fin = []
                    for n in active:
                        gj = gcd(G, n)
                        if gj == 1:
                            continue
                        if gj < n:
                            res[n] = gj
                            fin.append(n)
                        else:
                            d = _backtrack(n, X % n, YS % n, c)
                            res[n] = d if d else rho(n, Y % n, c + 1)
                            fin.append(n)
                    if fin:
                        surv = [n for n in active if n not in fin]
                        if not surv:
                            active = []
                            break
                        if len(surv) == 1:
                            n = surv[0]
                            res[n] = rho(n, Y % n, c)
                            active = []
                            break
                        xs = [X % n for n in surv]
                        ys = [Y % n for n in surv]
                        active = surv
                        M, X, Y = setup(active, xs, ys)
            r <<= 1
            if r > (1 << 24):
                for n in active:
                    res[n] = rho(n, Y % n, c + 1)
                active = []
                break
    for n in values:
        if n not in res:
            res[n] = rho(n)
    return res

def factorize_all(nums):
    results = {}
    order = []
    for n in nums:
        if n not in results:
            results[n] = []
            order.append(n)
    ms = []
    outs = []
    for n in order:
        if n >= 2:
            ms.append(n)
            outs.append(results[n])
    # batch primorial-GCD trial division via remainder trees
    early_pending = []
    for ci, chunk in enumerate(CHUNKS):
        act = [i for i in range(len(ms)) if ms[i] > 1]
        if not act:
            break
        if ci == len(CHUNKS) - 1:
            # the 1e6 chunk's root division is the expensive one: first pull
            # out primes and squares, which need no trial division at all
            keep = []
            for i in act:
                v = ms[i]
                r = isqrt(v)
                if r * r == v:
                    early_pending.append((v, outs[i]))
                    ms[i] = 1
                elif is_prime(v):
                    outs[i].append(v)
                    ms[i] = 1
                else:
                    keep.append(i)
            act = keep
            if not act:
                break
        bound, P = chunk[0], chunk[1]
        sub = [ms[i] for i in act]
        rems = _remainders(P, sub)
        bb = bound * bound
        for j, i in enumerate(act):
            m = sub[j]
            g = gcd(m, rems[j])
            if g > 1:
                m = _extract(m, g, chunk, outs[i])
            if m == 1:
                ms[i] = 1
            elif m <= bb:
                outs[i].append(m)
                ms[i] = 1
            else:
                ms[i] = m
    pending = early_pending + [(ms[i], outs[i]) for i in range(len(ms)) if ms[i] > 1]
    while pending:
        rho_needed = []
        nxt = []
        for v, out in pending:
            if v == 1:
                continue
            r = isqrt(v)
            if r * r == v:
                nxt.append((r, out))
                nxt.append((r, out))
                continue
            if v <= 1000000000000:
                # prime factors of residuals reaching here exceed 1e6
                # (early squares were split above), so v cannot be composite
                out.append(v)
                continue
            if is_prime(v):
                out.append(v)
                continue
            pp = _higher_power(v)
            if pp is not None:
                base, e = pp
                for _ in range(e):
                    nxt.append((base, out))
                continue
            rho_needed.append((v, out))
        pending = nxt
        if rho_needed:
            by_val = {}
            for v, out in rho_needed:
                by_val.setdefault(v, []).append(out)
            vals = list(by_val)
            splits = _p1_stage(vals)
            rest = [v for v in vals if v not in splits]
            if rest:
                sh, rest = _shared_splits(rest)
                splits.update(sh)
            if rest:
                splits.update(_pack_rho(rest) if len(rest) >= 3 else {v: rho(v) for v in rest})
            for v, outs_ in by_val.items():
                d = splits[v]
                for out in outs_:
                    pending.append((d, out))
                    pending.append((v // d, out))
    return [sorted(results[n]) for n in nums]

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_path = None
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        names.sort()
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_path = os.path.join(out_dir, name[:-3] + ".out")
    else:
        data = sys.stdin.buffer.read()
    vals = list(map(int, data.split()))
    if not vals:
        return
    n = vals[0]
    nums = vals[1:1 + n]
    facs = factorize_all(nums)
    text = "\n".join(" ".join(map(str, f)) for f in facs) + "\n"
    if out_path is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)

if __name__ == "__main__":
    main()
