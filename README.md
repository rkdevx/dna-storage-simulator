# DNA Data Storage Simulation

![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue)
![Dependencies: none](https://img.shields.io/badge/dependencies-none-brightgreen)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Tests: 24](https://img.shields.io/badge/tests-24%20passing-brightgreen)

A laptop simulation of storing data in synthetic DNA: encode bytes
into DNA strands, simulate the errors real synthesis and sequencing
make, then recover the original data.

No real DNA is made or read. The point is to test a design honestly --
including where it fails -- before anyone spends money in a lab.

Author: Radhakrishan. MIT licensed (see `LICENSE`).

## Quick start

No install, no dependencies. Python 3.9+ standard library only.

```bash
python3 demo.py                  # sample photo, included
python3 demo.py my_photo.jpg     # any file: video, audio, code, text
python3 demo.py song.mp3 --trials 10
```

### What the demo prints

A report card for your file -- how many strands it needs, net density
with primers counted, whether the data survives simulated errors, and
what making real DNA would cost (always a range, never one headline
number). The same report card is also written to `report.html`, a
single self-contained page with charts (strand layout, recovery,
density, cost range, lifetime) that opens in any browser -- no server
needed. Use `--html PATH` to choose where it goes, or `--no-html` for
terminal output only. Actual output for the included sample photo:

```text
==============================================================
DNA STORAGE REPORT CARD
==============================================================
File        : sample_photo.png (photo)
Size        : 5,478 bytes
Design      : 15x coverage, 50% redundancy, enzymatic errors, 5% dropout

Strands     : 173 x 256 bases (primer 20 + index 16 + payload 192 + CRC 8 + primer 20)
Total bases : 44,288
Net density : 0.99 bits/base, primers counted (1.17 if you hide them)
Overhead    : 2.02x vs the 2 bits/base limit

Running the full simulation 5 times (encode, errors, dropout, decode)...
Recovered   : 5/5 trials, byte-for-byte exact
Droplets    : 153.4 of 173 strands (needed 115)
Screening   : 6.4% of candidate strands passed GC/homopolymer checks
First strand: ATCAGAGGAGCATCGACTGTTGGCATCCGTGACTAAATTAAGAATCCTATAGAATACACG...
Few trials, so treat the rate as an estimate. Use --trials for more.

Cost to make real DNA (range, price assumptions vary):
  synthesis $0.0001/base + sequencing $1000/Gb : $4.99
  synthesis $0.001/base + sequencing $100/Gb : $44.34
  synthesis $0.01/base + sequencing $10/Gb : $442.89
Range       : $4.99 to $442.89. Synthesis is nearly all of it.
Write time  : ~0.1 minutes at today's ~100 MB/day (batch setup extra)

Lifetime    : a hard disk lasts 3-5 years and needs recopying;
              DNA kept cold and dry can last centuries.
              DNA is for archives, not everyday storage --
              cost and write speed rule it out today.

Simulation by Radhakrishan. No real DNA was made.
HTML report : report.html (open it in a browser)
```

Small files get a real simulated run; large files get a labelled
scaling estimate.

## How it works

```text
  file bytes
      |
      v
  split into 48-byte segments  +  Raptor-style precode parity
      |
      v
  LT fountain droplets  (seed = index, screened: GC 45-55%,
      |                   homopolymer run <= 3)
      v
  DNA strands, 256 nt each
  [primer 20][index 16][payload 192][CRC-16 8][primer 20]
      |
      v
  simulated lab: synthesis + sequencing errors
  substitution / insertion / deletion / strand dropout /
  lognormal coverage skew (PCR bias)
      |
      v
  cluster reads -> consensus per cluster (profile-aware scoring)
      -> CRC check: bad strand = clean erasure, never silent garbage
      -> fountain decode -> verify against file hash
      |
      v
  original file, byte-for-byte -- or an honest failure
```

- **Outer code:** LT fountain droplets over the data segments plus a
  small Raptor-style precode, so lost strands are just erasures.
- **Per-strand CRC-16:** a corrupted strand is detected and dropped
  instead of silently poisoning the fountain decode.
- **Error channels, kept separate:** substitution, insertion, deletion,
  whole-strand dropout, and coverage skew. Three profiles:
  Illumina-like, enzymatic (deletion-dominated), and nanopore-like
  (indel-heavy).
- **Recovery:** CRC-guided repair is a last resort, and the result is
  verified against the file hash. If the hash fails, suspect droplets
  are dropped one at a time rather than all at once.
- **Register:** a local hash-chain register stores only hashes and
  metadata (file hash, strand manifest root, codec version, primer
  IDs) -- never the data itself. Tampering with the data or an old
  entry is detected.

## Benchmarks

Measured with this code, K = 128 segments (6,144 bytes), 5% strand
dropout. Density counts primers -- hiding them is how overhead
disappears on paper.

![Recovery by setting](assets/recovery.png)

| Profile | Coverage | Redundancy | Recovery | Density |
|---|---|---|---|---|
| enzymatic | 15x | 25% | 30/30 trials | 1.20 bits/nt |
| enzymatic | 20x / 30x | 25% | 30/30 trials | 1.20 bits/nt |
| nanopore (8% indel) | 30x | 30% | 7/7 trials | 1.15 bits/nt |
| nanopore (15% indel) | 30x | 45% | 7/7 trials | 1.03 bits/nt |
| nanopore (15% indel) | 15x | 60% | 6/7 trials | 0.94 bits/nt |
| nanopore (15% indel) | 15x | 30% | 0/7 trials | 1.15 bits/nt |

Run a short version yourself: `python3 benchmark.py` (3 trials per row
by default, takes a few minutes). Regenerate the graphs with
`python3 make_graphs.py` (needs matplotlib; the codec does not).

Two findings worth knowing:

- **Coverage beats redundancy.** At 10x coverage with 15% redundancy,
  recovery was 0%: dropout plus coverage skew starved too many strands
  of reads. Raising coverage fixed it more cheaply than adding strands,
  because synthesis -- not sequencing -- dominates cost.
- **Longer strands do not help.** 64/80/96-byte payloads raise density
  on paper (1.39/1.45/1.49 bits/nt) but screening accept rate and
  recovery collapse. 48 bytes is the balance point in this design.

![Density vs payload size](assets/density.png)

Cost, for scale: storing 1 MB at the enzymatic sweet spot works out to
roughly **$756-$6,448** depending on synthesis price assumptions
($0.0001-$0.001/base). Writing 1 TB at today's ~100 MB/day would take
about 27 years; tape does it in ~42 minutes. See `cost_dashboard.html`
(regenerate with `python3 cost_dashboard.py`).

## Limitations

- Simulation only. Primers are assumed trimmed from reads; truncation
  and contamination channels are not modelled.
- Trial counts are small (7-30), so "30/30" means roughly 90%+, not a
  proven 99%.
- Nanopore-style reads at low coverage and low redundancy still fail
  (see table). Sync-marker strands were tried and lost to the plain
  format; the module is kept in `sync_marker.py` with its tests.
- Costs are scenario ranges from published anchors, not vendor quotes.

## Run it locally

Download or clone this repo, then from inside the folder:

```bash
python3 demo.py                              # sample photo report card
python3 demo.py path/to/your/file.mp4        # your own file
# both also write report.html -- open it in a browser for the chart version
python3 -m unittest discover -s tests        # 24 unit tests
python3 benchmark.py                         # short benchmark (minutes)
python3 cost_dashboard.py                    # rebuild cost_dashboard.html
```

Everything runs offline. Only `make_graphs.py` needs an extra package
(matplotlib), and only if you want to redraw the graphs.

## Files

| File | What it is |
|---|---|
| `dna_storage.py` | The codec: encode, error simulation, recovery, register |
| `demo.py` | Report card for any file (terminal + `report.html`) |
| `benchmark.py` | Short reproducible benchmark |
| `make_graphs.py` | Redraws the README graphs from the measured numbers |
| `assets/` | Benchmark graphs used above |
| `crc_erasure.py` | Per-strand CRC-16 + erasure conversion |
| `sync_marker.py` | Sync-marker strand format (tried, measured, kept) |
| `dna_storage_params.json` | Parameters, each marked source or assumption |
| `dna_params.py` | Loads and validates the parameter file |
| `cost_dashboard.py` / `.html` | Cost and write/read time ranges |
| `tests/` | 24 unit tests |
| `examples/sample_photo.png` | Sample file for the demo |

## Why

DNA can hold data for centuries without recopying, which no disk or
tape can. It is far too slow and expensive today for anything except
deep archives. This project is a way to explore that trade-off with
real numbers instead of a formula -- and to show the failures, not
just the successes.
