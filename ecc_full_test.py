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

from ecc_xor_skip_demo import (A, G, GX, GY, P, BitTagOracle, mstr,
                               point_add, point_neg, scalar_mult)

N_ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
B = 7
N_BITS = 256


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
