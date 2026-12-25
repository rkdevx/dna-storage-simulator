"""DNA data storage simulation.

Encodes bytes into synthetic DNA strands (256 nt, 48-byte payload),
simulates synthesis/sequencing errors, and recovers the data with
clustering, consensus and an LT fountain outer code.

This is a laptop simulation. No real DNA is made or read.
Author: Radhakrishan. MIT licensed.
"""
import binascii
import hashlib
import json
import math
import random
from collections import Counter

import crc_erasure
from crc_erasure import GoodStrand, pack_strand_dna, unpack_strand_dna

BASES = "ACGT"
BASE_IDX = {b: i for i, b in enumerate(BASES)}

SEGMENT = 48
PRIMER_LEN = 20
INDEX_NT = 16
PAYLOAD_NT = SEGMENT * 4
CRC_NT = 8
INNER_NT = INDEX_NT + PAYLOAD_NT + CRC_NT
STRAND_NT = PRIMER_LEN * 2 + INNER_NT
GC_LO, GC_HI = 0.45, 0.55
MAX_RUN = 3
COVERAGE_SIGMA = 0.7
CONSENSUS_MAX_READS = 6

def configure(segment):
    global SEGMENT, PAYLOAD_NT, INNER_NT, STRAND_NT
    SEGMENT = segment
    PAYLOAD_NT = SEGMENT * 4
    INNER_NT = INDEX_NT + PAYLOAD_NT + CRC_NT
    STRAND_NT = PRIMER_LEN * 2 + INNER_NT

PROFILES = {
    "illumina":   (0.005, 0.0005, 0.0005),
    "enzymatic":  (0.005, 0.002, 0.015),
    "nanopore8":  (0.0, 0.04, 0.04),
    "nanopore15": (0.0, 0.075, 0.075),
}


def gc_content(dna):
    return sum(1 for c in dna if c in "GC") / len(dna) if dna else 0.0

def max_homopolymer(dna):
    best = run = 1
    for i in range(1, len(dna)):
        run = run + 1 if dna[i] == dna[i - 1] else 1
        best = max(best, run)
    return best if dna else 0

def _make_primer(seed):
    rng = random.Random(seed)
    while True:
        p = "".join(rng.choice(BASES) for _ in range(PRIMER_LEN))
        if 0.45 <= gc_content(p) <= 0.55 and max_homopolymer(p) <= 2:
            return p

PRIMER_F = _make_primer(101)
PRIMER_R = _make_primer(202)
PRIMER_IDS = ("primerF-v8", "primerR-v8")


class Register:

    def __init__(self):
        self.blocks = []

    @staticmethod
    def _block_hash(block):
        body = {k: block[k] for k in
                ("index", "timestamp", "owner", "metadata", "prev_hash")}
        return hashlib.sha256(
            json.dumps(body, sort_keys=True).encode()).hexdigest()

    def add(self, data: bytes, strands, owner: str, timestamp=None):
        manifest = hashlib.sha256(
            "".join(sorted(hashlib.sha256(s.encode()).hexdigest()
                           for s in strands)).encode()).hexdigest()
        metadata = {
            "file_hash": hashlib.sha256(data).hexdigest(),
            "manifest_root": manifest,
            "codec_version": "1.0",
            "primer_ids": list(PRIMER_IDS),
            "strand_count": len(strands),
            "strand_nt": STRAND_NT,
        }
        block = {
            "index": len(self.blocks),
            "timestamp": timestamp if timestamp is not None else time.time(),
            "owner": owner,
            "metadata": metadata,
            "prev_hash": self.blocks[-1]["block_hash"] if self.blocks
                         else "0" * 64,
        }
        block["block_hash"] = self._block_hash(block)
        self.blocks.append(block)
        return block

    def verify_chain(self):
        for i, block in enumerate(self.blocks):
            if block["block_hash"] != self._block_hash(block):
                return False
            expect_prev = self.blocks[i - 1]["block_hash"] if i else "0" * 64
            if block["prev_hash"] != expect_prev:
                return False
        return True

    def verify_data(self, block_index: int, data: bytes):
        return (hashlib.sha256(data).hexdigest()
                == self.blocks[block_index]["metadata"]["file_hash"])


def _robust_soliton_cdf(k, c=0.03, delta=0.5):
    rho = [0.0] * (k + 1)
    rho[1] = 1.0 / k
    for d in range(2, k + 1):
        rho[d] = 1.0 / (d * (d - 1))
    r = c * math.log(k / delta) * math.sqrt(k)
    tau = [0.0] * (k + 1)
    pivot = int(k / r) if r > 0 else k
    for d in range(1, k + 1):
        if d < pivot:
            tau[d] = r / (d * k)
        elif d == pivot:
            tau[d] = r * math.log(r / delta) / k
    total = sum(rho) + sum(tau)
    cdf, acc = [], 0.0
    for d in range(1, k + 1):
        acc += (rho[d] + tau[d]) / total
        cdf.append((acc, d))
    cdf[-1] = (1.0, k)
    return cdf

_CDF_CACHE = {}

def droplet_neighbours(seed: int, k: int):
    if k not in _CDF_CACHE:
        _CDF_CACHE[k] = _robust_soliton_cdf(k)
    rng = random.Random(seed)
    u = rng.random()
    degree = next(d for acc, d in _CDF_CACHE[k] if u <= acc)
    return rng.sample(range(k), degree)

def parse_inner(dna: str):
    if len(dna) != INNER_NT:
        return None
    result = unpack_strand_dna(dna, SEGMENT)
    if isinstance(result, GoodStrand):
        return result.index, result.payload
    return None

def parity_masks(k):
    p = max(8, k // 8)
    rng = random.Random(424242 + k)
    masks = []
    for _ in range(p):
        mask = 0
        for j in range(k):
            if rng.random() < 0.5:
                mask |= 1 << j
        masks.append(mask)
    return masks

# Fountain droplets are screened for GC content and homopolymer runs.
def encode(data: bytes, redundancy: float, rng_seed=1234):
    k = (len(data) + SEGMENT - 1) // SEGMENT
    padded = data + bytes(k * SEGMENT - len(data))
    segments = [int.from_bytes(padded[i * SEGMENT:(i + 1) * SEGMENT], "big")
                for i in range(k)]
    for mask in parity_masks(k):
        acc = 0
        m = mask
        while m:
            bit = (m & -m).bit_length() - 1
            acc ^= segments[bit]
            m &= m - 1
        segments.append(acc)
    n_strands = math.ceil(k * (1 + redundancy))
    rng = random.Random(rng_seed)
    strands, tries, degrees = [], 0, []
    seen_seeds = set()
    while len(strands) < n_strands:
        seed = rng.getrandbits(32)
        if seed in seen_seeds:
            continue
        seen_seeds.add(seed)
        tries += 1
        neighbours = droplet_neighbours(seed, len(segments))
        acc = 0
        for j in neighbours:
            acc ^= segments[j]
        payload = acc.to_bytes(SEGMENT, "big")
        strand = PRIMER_F + pack_strand_dna(seed, payload) + PRIMER_R
        if not (GC_LO <= gc_content(strand) <= GC_HI):
            continue
        if max_homopolymer(strand) > MAX_RUN:
            continue
        strands.append(strand)
        degrees.append(len(neighbours))
    stats = {"k": k, "tries": tries,
             "accept_rate": n_strands / tries,
             "mean_degree": sum(degrees) / len(degrees)}
    return strands, stats

def decode_droplets(droplets, k, orig_len):
    masks = parity_masks(k)
    rows = []
    for seed, payload in droplets.items():
        mask = 0
        for j in droplet_neighbours(seed, k + len(masks)):

            mask ^= (1 << j) if j < k else masks[j - k]
        rows.append([mask, int.from_bytes(payload, "big")])
    pivots = {}
    for mask, val in rows:
        while mask:
            pivot = mask.bit_length() - 1
            if pivot in pivots:
                pm, pv = pivots[pivot]
                mask ^= pm
                val ^= pv
            else:
                pivots[pivot] = (mask, val)
                break
    if len(pivots) < k:
        return None
    solution = [0] * k
    for pivot in sorted(pivots):
        mask, val = pivots[pivot]
        acc = val
        m = mask & ~(1 << pivot)
        while m:
            bit = (m & -m).bit_length() - 1
            acc ^= solution[bit]
            m &= m - 1
        solution[pivot] = acc
    out = b"".join(s.to_bytes(SEGMENT, "big") for s in solution)
    return out[:orig_len]


def simulate_read(inner: str, profile, rng: random.Random) -> str:
    p_sub, p_ins, p_del = profile
    out = []
    for ch in inner:
        if rng.random() < p_ins:
            out.append(rng.choice(BASES))
        r = rng.random()
        if r < p_del:
            continue
        if r < p_del + p_sub:
            out.append(rng.choice([b for b in BASES if b != ch]))
        else:
            out.append(ch)
    if rng.random() < p_ins:
        out.append(rng.choice(BASES))
    return "".join(out)

def _poisson(lam, rng):
    if lam <= 0:
        return 0
    limit = math.exp(-lam)
    count, p = 0, 1.0
    while True:
        p *= rng.random()
        if p <= limit:
            return count
        count += 1

def coverage_reads(rng, mean):
    lam = mean * math.exp(
        COVERAGE_SIGMA * rng.gauss(0, 1) - COVERAGE_SIGMA ** 2 / 2)
    return _poisson(lam, rng)

def simulate_pool(strands, profile_name, dropout, rng, coverage_mean):
    profile = PROFILES[profile_name]
    reads, truth, keep_u = [], [], []
    for idx, strand in enumerate(strands):
        if rng.random() < dropout:
            continue
        inner = strand[PRIMER_LEN:PRIMER_LEN + INNER_NT]
        for _ in range(coverage_reads(rng, coverage_mean)):
            reads.append(simulate_read(inner, profile, rng))
            truth.append(idx)
            keep_u.append(rng.random())
    order = list(range(len(reads)))
    rng.shuffle(order)
    return ([reads[i] for i in order], [truth[i] for i in order],
            [keep_u[i] for i in order])


def _cluster_by_kmers(reads, kmer_sets, min_shared):
    kmer_owner = {}
    clusters = []
    for idx, kmers in enumerate(kmer_sets):
        votes = Counter()
        for km in kmers:
            owner = kmer_owner.get(km)
            if owner is not None:
                votes[owner] += 1
        if votes:
            best, best_count = votes.most_common(1)[0]
        else:
            best, best_count = None, 0
        if best is not None and best_count >= min_shared:
            cid = best
        else:
            cid = len(clusters)
            clusters.append([])
        clusters[cid].append(idx)




        if len(clusters[cid]) <= 2:
            for km in kmers:
                if km not in kmer_owner:
                    kmer_owner[km] = cid
    return clusters

def cluster_by_index(reads, prefix_len=48, kmer=8, min_shared=5):
    kmer_sets = []
    for read in reads:
        prefix = read[:prefix_len]
        kmer_sets.append({prefix[i:i + kmer]
                          for i in range(len(prefix) - kmer + 1)})
    return _cluster_by_kmers(reads, kmer_sets, min_shared)

def _read_sketch(read, kmer=10, sample_mod=2):
    mask = (1 << (2 * kmer)) - 1
    sketch = set()
    code = 0
    for i, ch in enumerate(read):
        code = ((code << 2) | BASE_IDX[ch]) & mask
        if i >= kmer - 1 and\
                ((code * 2654435761) & 0xFFFFFFFF) % sample_mod == 0:
            sketch.add(code)
    return sketch

def cluster_edit_aware(reads, kmer=10, sample_mod=2, min_shared=3):
    kmer_sets = [_read_sketch(read, kmer, sample_mod) for read in reads]
    return _cluster_by_kmers(reads, kmer_sets, min_shared)


def align(ref: str, read: str, band=18, sub_cost=1, gap_cost=1):
    n, m = len(ref), len(read)
    if abs(n - m) > band:
        return None
    INF = 10 ** 9
    dp = [[INF] * (m + 1) for _ in range(n + 1)]
    dp[0][0] = 0
    for i in range(n + 1):
        lo = i - band
        if lo < 0:
            lo = 0
        hi = i + band
        if hi > m:
            hi = m
        row = dp[i]
        prev = dp[i - 1] if i else None
        refch = ref[i - 1] if i else ""
        for j in range(lo, hi + 1):
            if i == 0 and j == 0:
                continue
            best = INF
            if i and j:
                cost = prev[j - 1] + (sub_cost if refch != read[j - 1] else 0)
                if cost < best:
                    best = cost
            if i:
                cost = prev[j] + gap_cost
                if cost < best:
                    best = cost
            if j:
                cost = row[j - 1] + gap_cost
                if cost < best:
                    best = cost
            row[j] = best
    if dp[n][m] >= INF:
        return None
    aligned = ["-"] * n
    insertions = {i: [] for i in range(n + 1)}
    i, j = n, m
    while i or j:
        if i and j and dp[i][j] == dp[i - 1][j - 1] +\
                (sub_cost if ref[i - 1] != read[j - 1] else 0):
            aligned[i - 1] = read[j - 1]
            i, j = i - 1, j - 1
        elif i and dp[i][j] == dp[i - 1][j] + gap_cost:
            aligned[i - 1] = "-"
            i -= 1
        elif j and dp[i][j] == dp[i][j - 1] + gap_cost:
            insertions[i].append(read[j - 1])
            j -= 1
        else:
            return None
    return aligned, {i: "".join(reversed(v)) for i, v in insertions.items()}

def consensus(reads, ref, band=8, ins_thr=0.25, sub_cost=1,
              gap_cost=1, ins_mode="string"):
    votes = [[0, 0, 0, 0, 0] for _ in ref]
    ins_votes = [None] * (len(ref) + 1)
    used = 0
    for read in reads:
        if read == ref:
            aligned = list(ref)
            insertions = {}
        else:
            result = align(ref, read, band=band, sub_cost=sub_cost,
                           gap_cost=gap_cost)
            if result is None:
                continue
            aligned, insertions = result
        used += 1
        for row, ch in zip(votes, aligned):
            row[BASE_IDX.get(ch, 4)] += 1
        for i, s in insertions.items():
            if s:
                if ins_votes[i] is None:
                    ins_votes[i] = Counter()
                ins_votes[i][s] += 1
    if not used:
        return ref
    threshold = used * ins_thr

    out = []
    for i in range(len(ref) + 1):
        if ins_votes[i]:
            if ins_mode == "perbase":





                pos = 0
                while pos <= 4:
                    base_votes = Counter()
                    for s_ins, c_ins in ins_votes[i].items():
                        if len(s_ins) > pos:
                            base_votes[s_ins[pos]] += c_ins
                    if not base_votes:
                        break
                    modal_base, cnt = base_votes.most_common(1)[0]
                    if cnt > threshold:
                        out.append(modal_base)
                        pos += 1
                    else:
                        break
            else:
                modal_ins, cnt = ins_votes[i].most_common(1)[0]
                if cnt > threshold:
                    out.append(modal_ins)
        if i < len(ref):
            row = votes[i]
            modal = max(range(5), key=lambda j: row[j])
            if modal != 4:
                out.append(BASES[modal])
    return "".join(out)

def _dna_to_int(dna):
    val = 0
    for ch in dna:
        idx = BASE_IDX.get(ch)
        if idx is None:
            return None
        val = (val << 2) | idx
    return val

def crc_guided_fix(dna: str):
    n = len(dna)
    if abs(n - INNER_NT) > 1:
        return None
    val = _dna_to_int(dna)
    if val is None:
        return None
    frame_len = (INDEX_NT + PAYLOAD_NT + CRC_NT) // 4
    body_len = frame_len - 2

    found = {}

    def check(candidate_val):
        frame = candidate_val.to_bytes(frame_len, "big")
        if binascii.crc_hqx(frame[:body_len], 0xFFFF) ==\
                int.from_bytes(frame[body_len:], "big"):
            parsed = parse_inner(crc_erasure.bytes_to_dna(frame))
            if parsed is not None:
                found[parsed] = True
        return None

    if n == INNER_NT:
        for pos in range(n):
            shift = 2 * (n - 1 - pos)
            cur = (val >> shift) & 3
            for v in range(4):
                if v == cur:
                    continue
                check(val ^ ((cur ^ v) << shift))
    elif n == INNER_NT + 1:
        for pos in range(n):
            shift = 2 * (n - 1 - pos)
            cand = ((val >> (shift + 2)) << shift) | (val & ((1 << shift) - 1))
            check(cand)
    else:
        for pos in range(n + 1):
            shift = 2 * (n - pos)
            high = (val >> shift) << (shift + 2)
            low = val & ((1 << shift) - 1) if shift else 0
            for v in range(4):
                check(high | (v << shift) | low)






    return next(iter(found)) if len(found) == 1 else None

def _consensus_iter(reads, ref, band, ins_thr=0.25, rounds=4,
                    sub_cost=3, gap_cost=2, ins_mode="perbase"):
    cons = ref
    for _ in range(rounds):
        new_cons = consensus(reads, cons, band=band, ins_thr=ins_thr,
                             sub_cost=sub_cost, gap_cost=gap_cost,
                             ins_mode=ins_mode)
        if new_cons == cons:
            break
        cons = new_cons
        if parse_inner(cons) is not None:
            break
    return cons

def _support_score(dna, reads):
    score = 0
    for read in reads[:10]:
        result = align(dna, read, band=25, sub_cost=3, gap_cost=2)
        if result is None:
            score += 200
            continue
        aligned, insertions = result
        score += sum(3 if a != b else 0
                     for a, b in zip(aligned, dna) if a != "-")
        score += 2 * sum(1 for a in aligned if a == "-")
        score += 2 * sum(len(v) for v in insertions.values())
    return score

def _candidate_rescue(chosen):
    candidates = []
    for ref0 in chosen[:3]:
        for ins_thr in (0.20, 0.25, 0.30):
            cons = _consensus_iter(chosen, ref0, band=25,
                                   ins_thr=ins_thr)
            if cons not in candidates:
                candidates.append(cons)
    exact = Counter()
    for cons in candidates:
        parsed = parse_inner(cons)
        if parsed is not None:
            exact[parsed] += 1
    if exact:
        seed, payload = exact.most_common(1)[0][0]
        return seed, payload, "consensus"
    guided = Counter()
    for cons in candidates:
        fixed = crc_guided_fix(cons)
        if fixed is not None:
            guided[fixed] += 1
    if not guided:
        return None
    if len(guided) == 1:
        seed, payload = next(iter(guided))
        return seed, payload, "guided"
    best = min(
        guided,
        key=lambda sp: _support_score(
            crc_erasure.pack_strand_dna(sp[0], sp[1]), chosen)
        - 5 * guided[sp])
    return best[0], best[1], "guided"

# Consensus first; CRC-guided repair only as a last resort.
def recover_cluster(reads, edit_aware=False, band=None):
    unverified_clean = None
    for read in reads:
        parsed = parse_inner(read)
        if parsed is None:
            continue
        if len(reads) < 4:
            return parsed[0], parsed[1], "clean"



        dist_thr = 25 if edit_aware else 8
        align_band = 25 if edit_aware else 10
        sample = reads[:8]
        support = 0
        for other in sample:
            result = align(read, other, band=align_band,
                           sub_cost=3 if edit_aware else 1,
                           gap_cost=2 if edit_aware else 1)
            if result is None:
                continue
            aligned, insertions = result
            dist = sum(1 for a, b in zip(aligned, read) if a != b)
            dist += sum(len(v) for v in insertions.values())
            if dist <= dist_thr:
                support += 1
        if support >= len(sample) / 2:
            return parsed[0], parsed[1], "clean"
        if unverified_clean is None:
            unverified_clean = parsed
        break
    if len(reads) < 2:
        if unverified_clean is not None:
            return unverified_clean[0], unverified_clean[1], "guided"
        return None
    chosen = sorted(reads, key=lambda r: abs(len(r) - INNER_NT))
    if edit_aware:



        for ref0 in chosen[:2]:
            cons = _consensus_iter(chosen, ref0, band=25)
            parsed = parse_inner(cons)
            if parsed is not None:
                return parsed[0], parsed[1], "consensus"
            fixed = crc_guided_fix(cons)
            if fixed is not None:
                return fixed[0], fixed[1], "guided"
        rescued = _candidate_rescue(chosen)
        if rescued is not None:
            return rescued
        if unverified_clean is not None:
            return unverified_clean[0], unverified_clean[1], "guided"
        return None
    if band is None:
        band = 8
    rounds = 2
    cons = None
    tried = 0
    for stage_reads in (6, 12, 20):
        subset = chosen[:stage_reads]
        if len(subset) <= tried and cons is not None:
            break
        tried = len(subset)
        if cons is None:
            cons = subset[0]
        for _ in range(rounds):
            new_cons = consensus(subset, cons, band=band)
            if new_cons == cons:
                break
            cons = new_cons
            parsed = parse_inner(cons)
            if parsed is not None:
                return parsed[0], parsed[1], "consensus"
        parsed = parse_inner(cons)
        if parsed is not None:
            return parsed[0], parsed[1], "consensus"
    fixed = crc_guided_fix(cons)
    if fixed is not None:
        return fixed[0], fixed[1], "guided"
    if len(chosen) > 1:
        cons = chosen[1]
        subset = chosen[:20]
        for _ in range(rounds):
            new_cons = consensus(subset, cons, band=band)
            if new_cons == cons:
                break
            cons = new_cons
            parsed = parse_inner(cons)
            if parsed is not None:
                return parsed[0], parsed[1], "consensus"
        fixed = crc_guided_fix(cons)
        if fixed is not None:
            return fixed[0], fixed[1], "guided"
    if unverified_clean is not None:
        return unverified_clean[0], unverified_clean[1], "guided"
    return None

def recover_clusters(reads, truth, edit_aware=False, band=None):
    if edit_aware:
        cluster_idx = cluster_edit_aware(reads)
    else:
        cluster_idx = cluster_by_index(reads)
    out = []
    wrong_assigned = 0
    for idxs in cluster_idx:
        majority_truth = Counter(truth[i] for i in idxs).most_common(1)[0][0]
        wrong_assigned += sum(1 for i in idxs if truth[i] != majority_truth)
        cluster_reads = [reads[i] for i in idxs]
        parsed = recover_cluster(cluster_reads, edit_aware=edit_aware,
                                 band=band)
        out.append([len(idxs), majority_truth, parsed])
    merge_rescued = 0
    if edit_aware:
        sketches = []
        for idxs in cluster_idx:
            sketch = set()
            for i in idxs:
                sketch |= _read_sketch(reads[i])
            sketches.append(sketch)
        failed = [i for i, entry in enumerate(out) if entry[2] is None]
        tried_pairs = set()
        consumed = set()
        for i in failed:
            if i in consumed or out[i][2] is not None:
                continue
            best_j, best_score = None, 0.0
            for j in failed:
                if j == i or j in consumed or out[j][2] is not None:
                    continue
                denom = min(len(sketches[i]), len(sketches[j]))
                if not denom:
                    continue
                score = len(sketches[i] & sketches[j]) / denom
                if score > best_score:
                    best_j, best_score = j, score
            if best_j is None or best_score < 0.10:
                continue
            pair = tuple(sorted((i, best_j)))
            if pair in tried_pairs:
                continue
            tried_pairs.add(pair)
            merged_reads = [reads[t] for t in
                            cluster_idx[i] + cluster_idx[best_j]]
            if len(merged_reads) > 48:
                continue
            parsed = recover_cluster(merged_reads, edit_aware=True)
            if parsed is not None:

                out[i][0] = len(merged_reads)
                out[i][2] = (parsed[0], parsed[1], "guided")
                consumed.add(best_j)
                merge_rescued += 1
    stats = {
        "reads": len(reads),
        "clusters": len(cluster_idx),
        "wrong_assigned_pct": (100.0 * wrong_assigned / len(reads)
                               if reads else 0.0),
        "merge_rescued": merge_rescued,
    }
    return [tuple(entry) for entry in out], stats

def droplets_from_clusters(clusters, max_pos, min_reads, seed_pos):
    droplets = {}
    guided = set()
    conflicted = set()
    for size, _pos, parsed in clusters:
        if parsed is None or size < min_reads:
            continue
        seed, payload, how = parsed
        if seed_pos.get(seed, 10 ** 9) >= max_pos:
            continue
        if seed in conflicted:
            continue
        if seed in droplets and droplets[seed] != payload:
            del droplets[seed]
            guided.discard(seed)
            conflicted.add(seed)
        else:
            droplets[seed] = payload
            if how == "guided":
                guided.add(seed)
            else:
                guided.discard(seed)
    return droplets, guided

# If the file hash fails, drop suspect droplets one at a time.
def decode_verified_info(droplets, guided_seeds, k, orig_len,
                         expected_hash):
    def attempt(drop):
        keep = {s: p for s, p in droplets.items() if s not in drop}
        out = decode_droplets(keep, k, orig_len)
        if out is not None and\
                hashlib.sha256(out).hexdigest() == expected_hash:
            return out
        return None

    out = attempt(set())
    if out is not None:
        return out, "all"
    guided = [s for s in guided_seeds if s in droplets]
    for seed in guided:
        out = attempt({seed})
        if out is not None:
            return out, "loo"



    for seed in droplets:
        if seed in guided_seeds:
            continue
        out = attempt({seed})
        if out is not None:
            return out, "loo-all"
    if 2 <= len(guided) <= 14:
        for i in range(len(guided)):
            for j in range(i + 1, len(guided)):
                out = attempt({guided[i], guided[j]})
                if out is not None:
                    return out, "pair"
    if guided:
        out = attempt(set(guided))
        if out is not None:
            return out, "drop-all"
    return None, "fail"

def decode_verified(droplets, guided_seeds, k, orig_len, expected_hash):
    return decode_verified_info(droplets, guided_seeds, k, orig_len,
                                expected_hash)[0]


def cost_per_mb(redundancy, coverage, synth_per_base, seq_per_gb):
    bits_per_nt = (SEGMENT * 8) / (STRAND_NT * (1 + redundancy))
    bases_per_mb = 8_388_608 / bits_per_nt
    synth = bases_per_mb * synth_per_base

    read_bases = bases_per_mb * (INNER_NT / STRAND_NT) * coverage
    seq = read_bases / 1e9 * seq_per_gb
    return synth, seq

def density_report(k):
    print("Net density, primers counted:")
    print(f"{'redundancy':>10} | {'strands':>7} | {'bits/nt, primers counted':>24} | "
          f"{'primers excluded':>17} | {'overhead x':>10}")
    for redundancy in (0.15, 0.20, 0.25, 0.30):
        n = math.ceil(k * (1 + redundancy))
        payload_bits = k * SEGMENT * 8
        net = payload_bits / (n * STRAND_NT)
        hidden = payload_bits / (n * INNER_NT)
        overhead = n * STRAND_NT / (payload_bits / 2)
        print(f"{redundancy:>9.0%} | {n:>7} | {net:>24.2f} | "
              f"{hidden:>17.2f} | {overhead:>9.2f}x")
    print()

