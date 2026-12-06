"""
Full-size ECC test (secp256k1, 256-bit private key) using the XOR-skip solver.

Everything here is a TEST keypair generated locally from --seed. Nothing is
fetched, and no real key is involved.

A 256-bit key can only be recovered here because the leak oracle confirms
the low m bits. Cost = m tag queries + 2^(256-m) point additions.
With m = 0 this is infeasible (~2^255 work).
"""

import argparse
import random
import time

N_ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
B = 7
N_BITS = 256



import argparse
import hashlib
import hmac
import random
import time

# ---- secp256k1 parameters -------------------------------------------------
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
A = 0
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
G = (GX, GY)
INF = None  # point at infinity


def point_add(p1, p2):
    """Affine addition. Handles infinity, doubling and inverse points."""
    if p1 is INF:
        return p2
    if p2 is INF:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return INF
        lam = (3 * x1 * x1 + A) * pow(2 * y1, -1, P) % P
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def point_neg(pt):
    return INF if pt is INF else (pt[0], (-pt[1]) % P)


def scalar_mult(k, pt):
    """Plain double-and-add (used once for Q and once for the start point)."""
    result, addend = INF, pt
    while k:
        if k & 1:
            result = point_add(result, addend)
        addend = point_add(addend, addend)
        k >>= 1
    return result


def mstr(value, n):
    """n-bit binary string with bit 0 printed on the left."""
    return "".join(str((value >> j) & 1) for j in range(n))


class BitTagOracle:
    """Authenticated per-bit oracle for the leaked bits."""

    def __init__(self, secret, n, key):
        self.key = key
        self.queries = 0
        self.tags = [self._tag(i, (secret >> i) & 1) for i in range(n)]

    def _tag(self, bit_index, bit_value):
        msg = f"{bit_index}:{bit_value}".encode()
        return hmac.new(self.key, msg, hashlib.sha256).digest()

    def verify(self, bit_index, bit_value):
        self.queries += 1
        return hmac.compare_digest(self._tag(bit_index, bit_value),
                                   self.tags[bit_index])


def solve(secret, n, m, seed):
    rng = random.Random(seed)
    Q = scalar_mult(secret, G)           # public key = the "target"
    oracle = BitTagOracle(secret, n, rng.randbytes(32))
    full_mask = (1 << n) - 1

    # ---------------- Phase 1: LEAK ----------------
    known, candidate = 0, 0
    for i in range(m):
        bit = 0 if oracle.verify(i, 0) else 1
        candidate |= bit << i
        known |= 1 << i
    free_mask = full_mask ^ known

    remaining_bits = n - m
    remaining_space = 1 << remaining_bits
    full_space = 1 << n

    print("1. LEAK: bits confirmed through authenticated tags")
    print(f"   known (1=locked)  {mstr(known, n)}   queries={oracle.queries}")
    print(f"   candidate k       {mstr(candidate, n)}   (free bits start at 0)")
    print(f"   diff = k ^ secret {mstr(candidate ^ secret, n)}")
    print(f"   free bits left: {remaining_bits} -> search space "
          f"2^{remaining_bits} = {remaining_space:,} (was 2^{n} = {full_space:,})\n")

    # ---------------- Phase 2: SKIP ----------------
    free_bits = [i for i in range(n) if (free_mask >> i) & 1]

    # Precompute 2^j * G and its negation for each free bit (one-time cost).
    table_pos = {j: scalar_mult(1 << j, G) for j in free_bits}
    table_neg = {j: point_neg(pt) for j, pt in table_pos.items()}

    t0 = time.perf_counter()
    k = candidate
    pt = scalar_mult(k, G)               # one full multiplication, then only adds
    steps = 1
    found = k if pt == Q else None

    if found is None:
        for i in range(1, 1 << len(free_bits)):
            j = free_bits[(i & -i).bit_length() - 1]    # Gray-code bit to flip
            if (k >> j) & 1:                            # bit 1 -> 0 : subtract
                pt = point_add(pt, table_neg[j])
            else:                                       # bit 0 -> 1 : add
                pt = point_add(pt, table_pos[j])
            k ^= 1 << j                                 # the XOR flip
            steps += 1
            if pt == Q:
                found = k
                break
    elapsed = time.perf_counter() - t0

    print("2. SKIP: Gray-code XOR flips, one point addition per step")
    print(f"   point additions: {steps:,} of {remaining_space:,} possible ({elapsed:.2f}s)")
    if found is None:
        raise RuntimeError("Secret was not found")

    print(f"   found k       {mstr(found, n)}")
    print(f"   secret bin    {mstr(secret, n)}")
    print(f"   secret        {found}")
    print(f"   diff          {mstr(found ^ secret, n)}   <- all zero")

    ok = scalar_mult(found, G) == Q
    print("\nVERIFICATION")
    print("--------------------------------")
    print(f"found * G == Q : {ok}")
    print(f"Q.x            : {Q[0]:064x}")
    if not ok:
        raise RuntimeError("Verification failed")

    print(f"\n   total cost: {oracle.queries} tag queries + {steps:,} point additions"
          f"   vs   ~2^{n-1} = {full_space // 2:,} unassisted")
    print("   each leaked bit halves the search; with m = 0 the skip does nothing.")
    return found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=32, help="secret width in bits")
    ap.add_argument("--m", type=int, default=16, help="bits confirmed by the leak")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--secret", type=lambda v: int(v, 0), default=None,
                    help="optional secret (decimal or 0x hex)")
    args = ap.parse_args()

    n, m = args.n, min(args.m, args.n)
    if args.secret is None:
        secret = random.Random(args.seed).getrandbits(n) or 1
    else:
        secret = args.secret
    if not 1 <= secret < (1 << n):
        raise ValueError(f"--secret must be in 1..{(1 << n) - 1}")

    Q = scalar_mult(secret, G)
    print(f"secp256k1 toy: n={n}-bit scalar, Q.x = {Q[0]:064x}\n")
    solve(secret, n, m, args.seed)

def field(label, value):
    print(f"  {label:<22}: {value}")


def compress(pt):
    return ("02" if pt[1] % 2 == 0 else "03") + f"{pt[0]:064x}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=240, help="leaked low bits (of 256)")
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()
    m = min(args.m, N_BITS)
    free = N_BITS - m
    if free > 24:
        raise SystemExit(f"{free} free bits = 2^{free} steps: too slow. Use --m >= 232.")

    rng = random.Random(args.seed)
    priv = rng.randrange(1, N_ORDER)
    Q = scalar_mult(priv, G)

    print("=== CURVE (public, known) ===")
    field("curve", "secp256k1:  y^2 = x^3 + 7  (mod p)")
    field("p (field prime)", f"{P:064x}")
    field("a, b", f"{A}, {B}")
    field("G.x", f"{GX:064x}")
    field("G.y", f"{GY:064x}")
    field("n (group order)", f"{N_ORDER:064x}")
    field("Q on curve?", (Q[1] ** 2 - Q[0] ** 3 - B) % P == 0)

    print("\n=== TEST PUBLIC KEY (the target; attacker knows this) ===")
    field("Q.x", f"{Q[0]:064x}")
    field("Q.y", f"{Q[1]:064x}")
    field("Q compressed", compress(Q))

    print("\n=== LEAK (attacker has this) ===")
    field("key width", f"{N_BITS} bits")
    field("leaked bits (m)", f"{m}  (bit 0 .. bit {m - 1})")
    field("unknown bits", f"{free}  (bit {m} .. bit {N_BITS - 1})")
    field("search space", f"2^{free} = {1 << free:,}")

    oracle = BitTagOracle(priv, N_BITS, rng.randbytes(32))
    candidate = 0
    for i in range(m):
        if not oracle.verify(i, 0):
            candidate |= 1 << i
    field("oracle queries", oracle.queries)
    field("candidate (hex)", f"{candidate:064x}")

    print("\n=== SKIP: Gray-code XOR walk (1 point add per step) ===")
    free_bits = list(range(m, N_BITS))
    pos = {j: scalar_mult(1 << j, G) for j in free_bits}
    neg = {j: point_neg(p) for j, p in pos.items()}

    t0 = time.perf_counter()
    k, pt, steps = candidate, scalar_mult(candidate, G), 1
    found = k if pt == Q else None
    if found is None:
        for i in range(1, 1 << free):
            j = free_bits[(i & -i).bit_length() - 1]
            pt = point_add(pt, neg[j] if (k >> j) & 1 else pos[j])
            k ^= 1 << j
            steps += 1
            if pt == Q:
                found = k
                break
    elapsed = time.perf_counter() - t0
    if found is None:
        raise SystemExit("not found")

    field("point additions", f"{steps:,} of {1 << free:,}")
    field("time", f"{elapsed:.2f}s")

    print("\n=== RESULT ===")
    field("recovered private key", f"{found:064x}")
    field("actual (test) key", f"{priv:064x}")
    field("match", found == priv)
    field("found*G == Q", scalar_mult(found, G) == Q)
    field("diff (k ^ secret)", mstr(found ^ priv, 8) + "... (all zero)" if found == priv else "MISMATCH")
    print(f"\n  cost: {oracle.queries} tag queries + {steps:,} point additions"
          f"  vs ~2^255 unassisted")


if __name__ == "__main__":
    main()
