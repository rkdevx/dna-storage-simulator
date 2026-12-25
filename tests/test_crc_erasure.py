"""Tests for crc_erasure.py — run with:  python3 -m unittest test_crc_erasure -v

Author: Radhakrishan, 2026-12-25. The point of every test: a good
strand passes, a corrupted strand is caught and becomes an erasure, and
corrupted payload is never returned as if it were good.
"""

import random
import unittest

from crc_erasure import (
    Erasure,
    GoodStrand,
    bytes_to_dna,
    crc16,
    dna_to_bytes,
    pack_strand,
    pack_strand_dna,
    unpack_strand,
    unpack_strand_dna,
    verify_and_split,
)

PAYLOAD = bytes(range(32))  # 32-byte payload, matching the parameters table


class TestCrc16(unittest.TestCase):
    def test_known_check_value(self):
        # CRC-16/CCITT-FALSE standard check value
        self.assertEqual(crc16(b"123456789"), 0x29B1)

    def test_empty_input(self):
        self.assertEqual(crc16(b""), 0xFFFF)


class TestStrandRoundTrip(unittest.TestCase):
    def test_good_strand_passes(self):
        frame = pack_strand(index=7, payload=PAYLOAD)
        result = unpack_strand(frame, payload_len=len(PAYLOAD))
        self.assertEqual(result, GoodStrand(index=7, payload=PAYLOAD))

    def test_frame_overhead_is_six_bytes(self):
        frame = pack_strand(index=0, payload=PAYLOAD)
        self.assertEqual(len(frame), len(PAYLOAD) + 6)


class TestCorruptionIsCaught(unittest.TestCase):
    def test_single_bit_flip_in_payload(self):
        frame = bytearray(pack_strand(index=3, payload=PAYLOAD))
        frame[10] ^= 0x01
        result = unpack_strand(bytes(frame), payload_len=len(PAYLOAD))
        self.assertIsInstance(result, Erasure)
        self.assertEqual(result.reason, "crc mismatch")

    def test_every_single_byte_corruption_is_caught(self):
        # Flip one bit at every position of the frame, index and CRC included:
        # none of them may come back as a good strand.
        frame = pack_strand(index=42, payload=PAYLOAD)
        for pos in range(len(frame)):
            corrupted = bytearray(frame)
            corrupted[pos] ^= 0x40
            result = unpack_strand(bytes(corrupted), payload_len=len(PAYLOAD))
            self.assertIsInstance(result, Erasure, f"position {pos} slipped through")

    def test_corrupted_index_is_caught(self):
        frame = bytearray(pack_strand(index=100, payload=PAYLOAD))
        frame[3] ^= 0xFF  # index now reads as a different strand
        result = unpack_strand(bytes(frame), payload_len=len(PAYLOAD))
        self.assertIsInstance(result, Erasure)

    def test_truncated_strand_is_erasure(self):
        frame = pack_strand(index=5, payload=PAYLOAD)[:-3]
        result = unpack_strand(frame, payload_len=len(PAYLOAD))
        self.assertIsInstance(result, Erasure)
        self.assertIn("bad length", result.reason)

    def test_random_corruptions_never_return_wrong_bytes(self):
        rng = random.Random(20261225)
        frame = pack_strand(index=9, payload=PAYLOAD)
        for _ in range(500):
            corrupted = bytearray(frame)
            for _ in range(rng.randint(1, 4)):
                corrupted[rng.randrange(len(corrupted))] ^= 1 << rng.randrange(8)
            result = unpack_strand(bytes(corrupted), payload_len=len(PAYLOAD))
            if isinstance(result, GoodStrand):
                # Only acceptable if corruption cancelled out to the original
                self.assertEqual(result.payload, PAYLOAD)
                self.assertEqual(result.index, 9)


class TestVerifyAndSplit(unittest.TestCase):
    def test_mixed_batch(self):
        good_frames = [pack_strand(i, bytes([i]) * 32) for i in range(5)]
        bad = bytearray(pack_strand(99, PAYLOAD))
        bad[8] ^= 0x02
        good, erasures = verify_and_split(good_frames + [bytes(bad)], payload_len=32)
        self.assertEqual(sorted(good), [0, 1, 2, 3, 4])
        self.assertEqual(len(erasures), 1)
        self.assertEqual(erasures[0].index, 99)

    def test_identical_duplicate_is_deduplicated(self):
        frame = pack_strand(1, PAYLOAD)
        good, erasures = verify_and_split([frame, frame], payload_len=32)
        self.assertEqual(good, {1: PAYLOAD})
        self.assertEqual(erasures, [])

    def test_conflicting_duplicate_becomes_erasure(self):
        # Two CRC-valid but different payloads claim index 1 (contamination):
        # reject both instead of guessing.
        a = pack_strand(1, b"A" * 32)
        b = pack_strand(1, b"B" * 32)
        good, erasures = verify_and_split([a, b], payload_len=32)
        self.assertEqual(good, {})
        self.assertEqual(len(erasures), 1)
        self.assertEqual(erasures[0].reason, "index conflict")


class TestDnaConversion(unittest.TestCase):
    def test_bytes_dna_round_trip(self):
        data = bytes(range(256))
        self.assertEqual(dna_to_bytes(bytes_to_dna(data)), data)

    def test_strand_dna_round_trip(self):
        dna = pack_strand_dna(index=12, payload=PAYLOAD)
        self.assertEqual(len(dna), (len(PAYLOAD) + 6) * 4)  # 4 nt per byte
        result = unpack_strand_dna(dna, payload_len=len(PAYLOAD))
        self.assertEqual(result, GoodStrand(index=12, payload=PAYLOAD))

    def test_substitution_in_dna_is_caught(self):
        dna = list(pack_strand_dna(index=12, payload=PAYLOAD))
        dna[40] = "A" if dna[40] != "A" else "C"  # one base substitution
        result = unpack_strand_dna("".join(dna), payload_len=len(PAYLOAD))
        self.assertIsInstance(result, Erasure)

    def test_invalid_base_is_erasure(self):
        dna = pack_strand_dna(index=12, payload=PAYLOAD)
        result = unpack_strand_dna("N" + dna[1:], payload_len=len(PAYLOAD))
        self.assertIsInstance(result, Erasure)

    def test_deletion_in_dna_is_erasure(self):
        dna = pack_strand_dna(index=12, payload=PAYLOAD)
        result = unpack_strand_dna(dna[:-4], payload_len=len(PAYLOAD))
        self.assertIsInstance(result, Erasure)


if __name__ == "__main__":
    unittest.main()
