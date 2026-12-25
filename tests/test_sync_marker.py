"""Tests for sync_marker.py — run with:  python3 -m unittest test_sync_marker -v

The point of every test: nanopore-style indels damage at most one block,
a single edit is repaired only when the repair is provably unique (CRC),
and unrecoverable blocks become erasures — never wrong bytes.
"""

import random
import unittest

from sync_marker import decode_sync_strand, encode_sync_strand

PAYLOAD = bytes(range(64))  # 4 blocks of 16 bytes
BLOCK = 16


def mutate(dna, pos, kind, rng):
    dna = list(dna)
    if kind == "substitution":
        dna[pos] = rng.choice([b for b in "ACGT" if b != dna[pos]])
    elif kind == "insertion":
        dna.insert(pos, rng.choice("ACGT"))
    elif kind == "deletion":
        del dna[pos]
    return "".join(dna)


class TestSyncMarker(unittest.TestCase):
    def test_clean_round_trip(self):
        dna = encode_sync_strand(PAYLOAD, BLOCK)
        result = decode_sync_strand(dna, len(PAYLOAD), BLOCK)
        self.assertEqual(result.payload, PAYLOAD)
        self.assertEqual(result.erasures, [])

    def test_single_insertion_repaired(self):
        dna = encode_sync_strand(PAYLOAD, BLOCK)
        # Insert a base inside block 1's data region
        pos = (8 + (16 + 3) * 4) + 8 + 20
        mutated = mutate(dna, pos, "insertion", random.Random(1))
        result = decode_sync_strand(mutated, len(PAYLOAD), BLOCK)
        self.assertEqual(result.payload, PAYLOAD)

    def test_single_deletion_repaired(self):
        dna = encode_sync_strand(PAYLOAD, BLOCK)
        pos = (8 + (16 + 3) * 4) * 2 + 8 + 30  # inside block 2
        mutated = mutate(dna, pos, "deletion", random.Random(2))
        result = decode_sync_strand(mutated, len(PAYLOAD), BLOCK)
        self.assertEqual(result.payload, PAYLOAD)

    def test_single_substitution_repaired(self):
        dna = encode_sync_strand(PAYLOAD, BLOCK)
        mutated = mutate(dna, 8 + 10, "substitution", random.Random(3))
        result = decode_sync_strand(mutated, len(PAYLOAD), BLOCK)
        self.assertEqual(result.payload, PAYLOAD)

    def test_destroyed_block_drops_only_that_block(self):
        dna = list(encode_sync_strand(PAYLOAD, BLOCK))
        # Scramble block 1's data region beyond single-edit repair
        start = (8 + (16 + 3) * 4) + 8
        rng = random.Random(4)
        for i in range(start, start + 40):
            dna[i] = rng.choice("ACGT")
        result = decode_sync_strand("".join(dna), len(PAYLOAD), BLOCK)
        self.assertIsNone(result.payload)
        self.assertEqual([e.block_index for e in result.erasures], [1])
        # Neighbouring blocks survive intact
        self.assertEqual(result.blocks[0], PAYLOAD[0:16])
        self.assertEqual(result.blocks[2], PAYLOAD[32:48])
        self.assertEqual(result.blocks[3], PAYLOAD[48:64])

    def test_marker_substitution_still_resyncs(self):
        dna = encode_sync_strand(PAYLOAD, BLOCK)
        marker_pos = 8 + (16 + 3) * 4  # block 1 marker
        mutated = mutate(dna, marker_pos + 2, "substitution", random.Random(5))
        result = decode_sync_strand(mutated, len(PAYLOAD), BLOCK)
        self.assertEqual(result.payload, PAYLOAD)

    def test_random_indels_never_return_wrong_bytes(self):
        rng = random.Random(20261225)
        dna = encode_sync_strand(PAYLOAD, BLOCK)
        for _ in range(200):
            mutated = dna
            for _ in range(rng.randint(1, 6)):
                kind = rng.choice(["substitution", "insertion", "deletion"])
                mutated = mutate(mutated, rng.randrange(len(mutated)), kind, rng)
            result = decode_sync_strand(mutated, len(PAYLOAD), BLOCK)
            for index, chunk in result.blocks.items():
                self.assertEqual(chunk, PAYLOAD[index * BLOCK:(index + 1) * BLOCK])
            if result.payload is not None:
                self.assertEqual(result.payload, PAYLOAD)


if __name__ == "__main__":
    unittest.main()
