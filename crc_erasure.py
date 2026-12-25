"""Per-strand CRC-16 + erasure conversion for the DNA storage simulation.

Author: Radhakrishan, 2026-12-25. Laptop simulation only.

Why this module exists
----------------------
Fountain / outer erasure decoders assume every droplet they receive is
correct. A strand with undetected corruption therefore poisons decoding
silently. This module attaches a CRC-16 to every strand (covering the index
as well as the payload) so that a corrupted strand is *detected* and turned
into a clean erasure for the outer code instead of wrong bytes.

Frame layout (bytes, before conversion to nucleotides)::

    [ index : 4 bytes, big-endian ]
    [ payload : payload_len bytes ]
    [ crc16 : 2 bytes, big-endian, over index + payload ]

Overhead: 6 bytes per strand (4 index + 2 CRC). In nucleotides that is
24 nt at 2 bits/nt, which must be counted in net-density accounting.

CRC variant: CRC-16/CCITT-FALSE (poly 0x1021, init 0xFFFF, no reflection,
no final XOR). Check value: crc16(b"123456789") == 0x29B1.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple, Union

__all__ = [
    "crc16",
    "pack_strand",
    "unpack_strand",
    "verify_and_split",
    "bytes_to_dna",
    "dna_to_bytes",
    "pack_strand_dna",
    "unpack_strand_dna",
    "GoodStrand",
    "Erasure",
    "INDEX_BYTES",
    "CRC_BYTES",
    "FRAME_OVERHEAD_BYTES",
]

INDEX_BYTES = 4
CRC_BYTES = 2
FRAME_OVERHEAD_BYTES = INDEX_BYTES + CRC_BYTES

_POLY = 0x1021
_INIT = 0xFFFF


def _build_table() -> List[int]:
    table = []
    for byte in range(256):
        crc = byte << 8
        for _ in range(8):
            crc = ((crc << 1) ^ _POLY) & 0xFFFF if crc & 0x8000 else (crc << 1) & 0xFFFF
        table.append(crc)
    return table


_TABLE = _build_table()


def crc16(data: bytes) -> int:
    """CRC-16/CCITT-FALSE of *data*. crc16(b"123456789") == 0x29B1."""
    crc = _INIT
    for byte in data:
        crc = ((crc << 8) ^ _TABLE[((crc >> 8) ^ byte) & 0xFF]) & 0xFFFF
    return crc


@dataclass(frozen=True)
class GoodStrand:
    """A strand that passed CRC: safe to hand to the outer decoder."""

    index: int
    payload: bytes


@dataclass(frozen=True)
class Erasure:
    """A strand that failed verification: an erasure, never wrong bytes.

    ``index`` is the index read from the frame when one could be read at all;
    it is *untrusted* (the corruption may be in the index itself), so the
    outer code should treat the position as unknown unless it has another
    way to identify the strand. ``reason`` is for logging/metrics.
    """

    index: Optional[int]
    reason: str


StrandResult = Union[GoodStrand, Erasure]


def pack_strand(index: int, payload: bytes) -> bytes:
    """Build a framed strand: index + payload + CRC16(index + payload)."""
    if not 0 <= index < 1 << (8 * INDEX_BYTES):
        raise ValueError(f"index out of range for {INDEX_BYTES} bytes: {index}")
    header = index.to_bytes(INDEX_BYTES, "big")
    body = header + payload
    return body + crc16(body).to_bytes(CRC_BYTES, "big")


def unpack_strand(frame: bytes, payload_len: int) -> StrandResult:
    """Verify one framed strand.

    Returns :class:`GoodStrand` only if length and CRC both check out;
    otherwise returns :class:`Erasure`. It never returns corrupted payload.
    """
    expected = INDEX_BYTES + payload_len + CRC_BYTES
    if len(frame) != expected:
        index = (
            int.from_bytes(frame[:INDEX_BYTES], "big")
            if len(frame) >= INDEX_BYTES
            else None
        )
        return Erasure(index=index, reason=f"bad length {len(frame)} != {expected}")
    body, crc_bytes = frame[:-CRC_BYTES], frame[-CRC_BYTES:]
    index = int.from_bytes(body[:INDEX_BYTES], "big")
    if crc16(body) != int.from_bytes(crc_bytes, "big"):
        return Erasure(index=index, reason="crc mismatch")
    return GoodStrand(index=index, payload=body[INDEX_BYTES:])


def verify_and_split(
    frames: Iterable[bytes], payload_len: int
) -> Tuple[Dict[int, bytes], List[Erasure]]:
    """Split received frames into good strands and erasures.

    Returns ``(good, erasures)`` where ``good`` maps index -> payload for the
    outer decoder. Duplicate good copies of the same strand are de-duplicated.
    Two *different* payloads claiming the same index (both CRC-valid, e.g.
    contamination) are both rejected as a conflict erasure rather than
    guessing which one is real.
    """
    good: Dict[int, bytes] = {}
    erasures: List[Erasure] = []
    conflicted = set()
    for frame in frames:
        result = unpack_strand(frame, payload_len)
        if isinstance(result, Erasure):
            erasures.append(result)
            continue
        if result.index in conflicted:
            erasures.append(Erasure(index=result.index, reason="index conflict"))
            continue
        existing = good.get(result.index)
        if existing is None:
            good[result.index] = result.payload
        elif existing != result.payload:
            del good[result.index]
            conflicted.add(result.index)
            erasures.append(Erasure(index=result.index, reason="index conflict"))
        # identical duplicate: ignore
    return good, erasures


# ---------------------------------------------------------------------------
# Nucleotide conversion (2 bits per base: A=00, C=01, G=10, T=11)
# ---------------------------------------------------------------------------

_BASES = "ACGT"
_BASE_VALUE = {base: value for value, base in enumerate(_BASES)}


def bytes_to_dna(data: bytes) -> str:
    """Encode bytes as nucleotides, 4 nt per byte, most-significant bits first."""
    return "".join(_BASES[(byte >> shift) & 0b11] for byte in data for shift in (6, 4, 2, 0))


def dna_to_bytes(dna: str) -> Optional[bytes]:
    """Decode nucleotides back to bytes; ``None`` on invalid base or length."""
    if len(dna) % 4 != 0:
        return None
    out = bytearray()
    for i in range(0, len(dna), 4):
        byte = 0
        for base in dna[i : i + 4]:
            value = _BASE_VALUE.get(base)
            if value is None:
                return None
            byte = (byte << 2) | value
        out.append(byte)
    return bytes(out)


def pack_strand_dna(index: int, payload: bytes) -> str:
    """Framed strand as a nucleotide string (primers not included)."""
    return bytes_to_dna(pack_strand(index, payload))


def unpack_strand_dna(dna: str, payload_len: int) -> StrandResult:
    """Verify a nucleotide strand; invalid/truncated reads become erasures."""
    frame = dna_to_bytes(dna)
    if frame is None:
        return Erasure(index=None, reason="invalid nucleotide read")
    return unpack_strand(frame, payload_len)
