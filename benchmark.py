"""Small reproducible benchmark. python3 benchmark.py [trials]

Default is 3 trials per row so it finishes quickly; the README table
comes from longer runs of the same code paths.
"""
import hashlib
import math
import random
import sys

import dna_storage as dna

DATA = random.Random(7).randbytes(128 * dna.SEGMENT)  # K = 128


def run(profile, coverage, redundancy, trials):
    strands, _ = dna.encode(DATA, redundancy)
    seed_pos = {}
    for pos, s in enumerate(strands):
        inner = s[dna.PRIMER_LEN:dna.PRIMER_LEN + dna.INNER_NT]
        seed_pos[dna.parse_inner(inner)[0]] = pos
    edit_aware = profile.startswith("nanopore")
    expected = hashlib.sha256(DATA).hexdigest()
    passed = 0
    for t in range(trials):
        rng = random.Random(50_000 + t)
        reads, truth, _ = dna.simulate_pool(
            strands, profile, 0.05, rng, coverage_mean=coverage)
        clusters, _ = dna.recover_clusters(reads, truth,
                                           edit_aware=edit_aware)
        drops, guided = dna.droplets_from_clusters(
            clusters, len(strands), 2, seed_pos)
        out = dna.decode_verified(drops, guided, 128, len(DATA), expected)
        passed += out == DATA
    density = len(DATA) * 8 / (len(strands) * dna.STRAND_NT)
    print(f"{profile:12s} cov {coverage:2d}x  redundancy {redundancy:.0%}  "
          f"recovered {passed}/{trials}  density {density:.2f} bits/nt")


if __name__ == "__main__":
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    run("enzymatic", 15, 0.25, trials)
    run("nanopore8", 15, 0.45, trials)
    run("nanopore15", 15, 0.60, trials)
    run("nanopore15", 15, 0.30, trials)
