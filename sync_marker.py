"""Nanopore sync-marker / edit-aware block recovery for DNA storage simulation.

Version 7 module. Laptop simulation only.

Problem
-------
Nanopore-like reads carry 5-15% insertion/deletion errors. A single indel
shifts every following base, so a fixed-offset decoder loses the whole
strand even though most of it is intact.

Approach
--------
Split the payload into blocks. Each block is framed as::

    [ sync marker : 8 nt, rotating known pattern ]
    [ block index : 1 byte ][ chunk ][ CRC-16 : 2 bytes ]  (as nucleotides)

Decoding resynchronises at each marker (searched approximately, in a window
around its expected position, so upstream indels do not matter). Each block
is then verified on its own:

- CRC passes            -> block recovered.
- CRC fails             -> try every single-nucleotide correction
                           (one substitution, one inserted base removed,
                           one deleted base restored) and keep a correction
                           only if exactly one candidate passes CRC.
- Still fails / ambiguous -> that block alone becomes an erasure for the
                           outer code. Neighbouring blocks are unaffected,
                           and corrupted bytes are never returned.

Overhead per block: 8 nt marker + 12 nt (index + CRC). With 16-byte chunks
that is 20 nt overhead per 64 nt of chunk; larger chunks amortise better
but lose more payload per dropped block. Tune ``block_bytes`` by sweep.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from crc_erasure import bytes_to_dna, crc16, dna_to_bytes

__all__ = [
    "MARKERS",
    "encode_sync_strand",
    "decode_sync_strand",
    "SyncResult",
    "BlockErasure",
]

# Rotating markers: pairwise distant, no homopolymer runs, balanced GC.
MARKERS = ["ACGTTGCA", "TGCACGTA", "CATGGTAC", "GTACCTGA"]
MARKER_NT = len(MARKERS[0])
_BLOCK_OVERHEAD_BYTES = 3  # 1 index + 2 CRC
_BASES = "ACGT"


@dataclass(frozen=True)
class BlockErasure:
    """One block that could not be recovered: drop only this droplet."""

    block_index: int
    reason: str


@dataclass(frozen=True)
class SyncResult:
    blocks: Dict[int, bytes]          # block_index -> chunk, CRC-verified
    erasures: List[BlockErasure]
    payload: Optional[bytes]          # full payload iff every block recovered


def _chunks(payload: bytes, block_bytes: int) -> List[bytes]:
    return [payload[i : i + block_bytes] for i in range(0, len(payload), block_bytes)]


def encode_sync_strand(payload: bytes, block_bytes: int = 16) -> str:
    """Encode payload as a sync-marked nucleotide strand (primers excluded)."""
    if block_bytes <= 0:
        raise ValueError("block_bytes must be positive")
    parts = []
    for i, chunk in enumerate(_chunks(payload, block_bytes)):
        # Index byte 0x1B (ACGT) se XOR hai: seedha 0 index AAAAAAAA
        # homopolymer ban jata tha aur strand screening
        # (max run <= 3) me hamesha fail hota tha.
        body = bytes([i ^ 0x1B]) + chunk
        frame = body + crc16(body).to_bytes(2, "big")
        parts.append(MARKERS[i % len(MARKERS)] + bytes_to_dna(frame))
    return "".join(parts)


def _hamming(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))


def _find_marker(dna: str, marker: str, expected: int, window: int = 8) -> Optional[int]:
    """Best approximate marker position near *expected* (Hamming <= 2)."""
    best_pos, best_dist = None, 3  # accept distance 0..2
    lo = max(0, expected - window)
    hi = min(len(dna) - MARKER_NT, expected + window)
    for pos in range(lo, hi + 1):
        dist = _hamming(dna[pos : pos + MARKER_NT], marker)
        if dist < best_dist:
            best_pos, best_dist = pos, dist
            if dist == 0:
                break
    return best_pos


def _verify_frame(frame: bytes, block_index: int, chunk_len: int) -> Optional[bytes]:
    if len(frame) != 1 + chunk_len + 2:
        return None
    body, crc_bytes = frame[:-2], frame[-2:]
    if body[0] ^ 0x1B != block_index:
        return None
    if crc16(body) != int.from_bytes(crc_bytes, "big"):
        return None
    return body[1:]


def _single_edit_candidates(segment: str):
    """All nucleotide strings one edit away from *segment*."""
    for i in range(len(segment)):  # one inserted base -> delete it
        yield segment[:i] + segment[i + 1 :]
    for i in range(len(segment) + 1):  # one deleted base -> restore it
        for base in _BASES:
            yield segment[:i] + base + segment[i:]
    for i in range(len(segment)):  # one substitution
        for base in _BASES:
            if base != segment[i]:
                yield segment[:i] + base + segment[i + 1 :]


def _recover_block(segment: str, block_index: int, chunk_len: int) -> Tuple[Optional[bytes], str]:
    frame = dna_to_bytes(segment)
    if frame is not None:
        chunk = _verify_frame(frame, block_index, chunk_len)
        if chunk is not None:
            return chunk, "clean"
    # Edit-aware repair: accept only a unique CRC-valid correction.
    found = set()
    for candidate in _single_edit_candidates(segment):
        frame = dna_to_bytes(candidate)
        if frame is None:
            continue
        chunk = _verify_frame(frame, block_index, chunk_len)
        if chunk is not None:
            found.add(chunk)
            if len(found) > 1:
                return None, "ambiguous correction"
    if len(found) == 1:
        return found.pop(), "single-edit repaired"
    return None, "crc mismatch, no unique repair"


def decode_sync_strand(dna: str, payload_len: int, block_bytes: int = 16) -> SyncResult:
    """Decode a sync-marked strand, dropping only unrecoverable blocks."""
    chunks = _chunks(bytes(payload_len), block_bytes)
    n_blocks = len(chunks)
    blocks: Dict[int, bytes] = {}
    erasures: List[BlockErasure] = []

    # Locate markers sequentially; each search window absorbs upstream indels.
    marker_positions: List[Optional[int]] = []
    expected = 0
    for i in range(n_blocks):
        pos = _find_marker(dna, MARKERS[i % len(MARKERS)], expected)
        marker_positions.append(pos)
        segment_nt = (len(chunks[i]) + _BLOCK_OVERHEAD_BYTES) * 4
        expected = (pos if pos is not None else expected) + MARKER_NT + segment_nt

    for i in range(n_blocks):
        pos = marker_positions[i]
        if pos is None:
            erasures.append(BlockErasure(i, "sync marker not found"))
            continue
        start = pos + MARKER_NT
        if i + 1 < n_blocks and marker_positions[i + 1] is not None:
            segment = dna[start : marker_positions[i + 1]]
        else:
            segment = dna[start : start + (len(chunks[i]) + _BLOCK_OVERHEAD_BYTES) * 4 + 8]
            # Trim possible trailing bases from a lengthened final segment is
            # handled by the edit-repair search; keep the window bounded.
            expected_len = (len(chunks[i]) + _BLOCK_OVERHEAD_BYTES) * 4
            if len(segment) > expected_len + 1:
                segment = segment[: expected_len + 1]
        chunk, _how = _recover_block(segment, i, len(chunks[i]))
        if chunk is None:
            erasures.append(BlockErasure(i, _how))
        else:
            blocks[i] = chunk

    payload = None
    if len(blocks) == n_blocks:
        payload = b"".join(blocks[i] for i in range(n_blocks))
    return SyncResult(blocks=blocks, erasures=erasures, payload=payload)
