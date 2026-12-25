"""Try the DNA storage simulation on any file.

    python3 demo.py                  # runs on examples/sample_photo.png
    python3 demo.py my_photo.jpg
    python3 demo.py song.mp3 --trials 10

Any file works -- photo, video, audio, code, text. To the codec it is
all just bytes. Small files get a real simulated run (encode, add
errors, decode, compare). Large files get a labelled scaling estimate,
because a full run would take too long on a laptop.

The report card prints in the terminal and is also written to
report.html, which opens in any browser (no server, no dependencies).
Use --html PATH to choose where it goes, or --no-html to skip it.

Author: Radhakrishan. Simulation only; no real DNA is made.
"""
import argparse
import hashlib
import html
import math
import os
import random
import sys

import dna_storage as dna

COVERAGE = 15        # reads per strand, the measured sweet spot
DROPOUT = 0.05       # 5% of strands never get read
PROFILE = "enzymatic"
MIN_READS = 2
MAX_REAL_BYTES = 12 * 1024
# (synthesis $/base, sequencing $/Gb). No vendor publishes a clean
# $/MB price, so cost is always shown as a range.
PRICES = [(1e-4, 1000), (1e-3, 100), (1e-2, 10)]


def redundancy_for(k):
    # Small files need more overhead: the fountain code has a longer
    # rank tail when K is small. Measured on real files, not assumed.
    return 0.50 if k < 128 else 0.35 if k < 256 else 0.25


def prepare(data):
    # Whitening (seeded XOR) before encoding, the way compression +
    # encryption would in a real system. Structured files otherwise
    # produce near-identical segments that break screening/clustering.
    # Tiny files are padded up to K=64 segments.
    rng = random.Random(2026)
    out = bytes(a ^ b for a, b in zip(data, rng.randbytes(len(data))))
    floor = 64 * dna.SEGMENT
    if len(out) < floor:
        out += rng.randbytes(floor - len(out))
    return out


def simulate(data, trials):
    """Full pipeline: encode -> errors -> cluster -> decode -> verify."""
    k = math.ceil(len(data) / dna.SEGMENT)
    strands, stats = dna.encode(data, redundancy_for(k))
    seed_pos = {}
    for pos, s in enumerate(strands):
        inner = s[dna.PRIMER_LEN:dna.PRIMER_LEN + dna.INNER_NT]
        seed_pos[dna.parse_inner(inner)[0]] = pos
    expected = hashlib.sha256(data).hexdigest()
    passed = droplets = 0
    for t in range(trials):
        rng = random.Random(90_000 + t)
        reads, truth, _ = dna.simulate_pool(
            strands, PROFILE, DROPOUT, rng, coverage_mean=COVERAGE)
        clusters, _ = dna.recover_clusters(reads, truth)
        drops, guided = dna.droplets_from_clusters(
            clusters, len(strands), MIN_READS, seed_pos)
        droplets += len(drops)
        out = dna.decode_verified(drops, guided, k, len(data), expected)
        passed += out == data
    return passed, droplets / trials, strands, stats


def kind_of(path):
    ext = os.path.splitext(path)[1].lower()
    return {".png": "photo", ".jpg": "photo", ".jpeg": "photo",
            ".gif": "photo/animation", ".webp": "photo",
            ".mp4": "video", ".mov": "video", ".mkv": "video",
            ".mp3": "audio", ".wav": "audio", ".m4a": "audio",
            ".txt": "text", ".md": "text", ".pdf": "document",
            ".py": "code", ".js": "code", ".ts": "code",
            ".java": "code", ".c": "code", ".cpp": "code",
            ".html": "code", ".css": "code", ".json": "data",
            ".csv": "data", ".zip": "archive"}.get(ext, "file")


def write_html_report(r, path):
    """Same report card as the terminal, as one self-contained page."""
    esc = html.escape

    def bar(pct, color):
        pct = max(0.0, min(100.0, pct))
        return (f'<div class="track"><div class="fill" '
                f'style="width:{pct:.1f}%;background:{color}"></div></div>')

    # Strand layout, drawn to scale.
    parts = [("primer", dna.PRIMER_LEN, "#94a3b8"),
             ("index", dna.INDEX_NT, "#f59e0b"),
             ("payload", dna.PAYLOAD_NT, "#2563eb"),
             ("CRC", dna.CRC_NT, "#16a34a"),
             ("primer", dna.PRIMER_LEN, "#94a3b8")]
    x, rects, legend = 0.0, [], []
    for name, nt, color in parts:
        w = nt / dna.STRAND_NT * 100
        rects.append(f'<rect x="{x:.2f}" y="0" width="{w:.2f}" '
                     f'height="18" fill="{color}"/>')
        legend.append(f'<span><i style="background:{color}"></i>'
                      f'{name} {nt} nt</span>')
        x += w
    strand_svg = ('<svg viewBox="0 0 100 18" preserveAspectRatio="none" '
                  'role="img" aria-label="DNA strand layout">'
                  + "".join(rects) + "</svg>")

    if r["real"]:
        pct = r["passed"] / r["trials"] * 100
        recovery = f"""
        <div class="big">{r['passed']}/{r['trials']} trials recovered,
        byte-for-byte exact</div>
        {bar(pct, '#16a34a' if pct == 100 else '#f59e0b')}
        <p>{r['droplets']:.1f} of {r['strands_total']:,} strands usable on
        average ({r['needed']:,} needed) &middot;
        {r['accept_rate']:.1%} of candidate strands passed GC/homopolymer
        screening.</p>
        <p class="note">Few trials, so treat the rate as an estimate.
        Run with <code>--trials 10</code> for more.</p>
        <p class="mono">First strand: {esc(r['first_strand'])}...</p>"""
    else:
        recovery = """
        <div class="big">Scaling estimate, not a run</div>
        <p>This file is large, so it was not simulated end to end.
        Basis: at K=128 this design recovered 30/30 trials. No recovery
        rate is claimed for this file.</p>"""

    # Cost spans orders of magnitude, so the bars use a log scale.
    lo = math.log10(r["totals"][0])
    hi = math.log10(r["totals"][-1])
    cost_rows = ""
    for (synth, seq), total in zip(PRICES, r["totals"]):
        width = 15 + 85 * (math.log10(total) - lo) / (hi - lo or 1)
        cost_rows += f"""
        <div class="cost"><span>synthesis ${synth:g}/base +
        sequencing ${seq}/Gb</span><strong>${total:,.2f}</strong></div>
        {bar(width, '#2563eb')}"""

    page = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>DNA storage report card - {esc(r['filename'])}</title>
<style>
  body {{ font-family: system-ui, -apple-system, sans-serif; margin: 0;
         background: #f1f5f9; color: #0f172a; line-height: 1.5; }}
  main {{ max-width: 760px; margin: 0 auto; padding: 24px 16px 40px; }}
  h1 {{ font-size: 1.6rem; margin: 0 0 4px; }}
  h2 {{ font-size: 1.05rem; margin: 0 0 10px; }}
  .sub {{ color: #475569; margin: 0 0 20px; }}
  section {{ background: #fff; border: 1px solid #e2e8f0;
             border-radius: 12px; padding: 18px 20px; margin-bottom: 16px; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit,
           minmax(150px, 1fr)); gap: 14px; }}
  .stat b {{ display: block; font-size: 1.35rem; }}
  .stat span {{ color: #475569; font-size: .85rem; }}
  .big {{ font-size: 1.2rem; font-weight: 650; margin-bottom: 10px; }}
  .track {{ background: #e2e8f0; border-radius: 999px; height: 12px;
            overflow: hidden; margin: 6px 0 12px; }}
  .fill {{ height: 100%; border-radius: 999px; }}
  svg {{ width: 100%; height: 18px; display: block; border-radius: 4px; }}
  .legend {{ display: flex; flex-wrap: wrap; gap: 12px; margin-top: 8px;
             font-size: .85rem; color: #475569; }}
  .legend i {{ display: inline-block; width: 10px; height: 10px;
               border-radius: 2px; margin-right: 5px; }}
  .cost {{ display: flex; justify-content: space-between; gap: 12px;
           flex-wrap: wrap; }}
  .note, footer {{ color: #64748b; font-size: .88rem; }}
  .mono {{ font-family: ui-monospace, monospace; font-size: .8rem;
           overflow-wrap: anywhere; color: #334155; }}
  code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 4px; }}
  footer {{ text-align: center; margin-top: 8px; }}
</style>
</head>
<body>
<main>
  <h1>DNA storage report card</h1>
  <p class="sub">{esc(r['filename'])} ({esc(r['kind'])}) &middot;
  simulation only, no real DNA was made</p>

  <section>
    <div class="grid">
      <div class="stat"><b>{r['size']:,}</b><span>bytes</span></div>
      <div class="stat"><b>{r['n_strands']:,}</b>
        <span>strands x {dna.STRAND_NT} bases</span></div>
      <div class="stat"><b>{r['bases']:,}</b><span>total bases</span></div>
      <div class="stat"><b>{r['density']:.2f}</b>
        <span>bits/base, primers counted</span></div>
    </div>
    <p>Design: {COVERAGE}x coverage, {r['redundancy']:.0%} redundancy,
    {PROFILE} errors, {DROPOUT:.0%} strand dropout.</p>
    {strand_svg}
    <div class="legend">{''.join(legend)}</div>
    <p>Net density is {r['density']:.2f} bits/base with primers counted
    ({r['density_hidden']:.2f} if you hide them) &mdash;
    {r['overhead']:.2f}x overhead vs the 2 bits/base limit.</p>
    {bar(r['density'] / 2 * 100, '#2563eb')}
    <p class="note">Bar: density against the 2 bits/base theoretical limit.</p>
  </section>

  <section>
    <h2>Recovery</h2>
    {recovery}
  </section>

  <section>
    <h2>Cost to make real DNA</h2>
    <p>Always a range, never one headline number &mdash; no vendor
    publishes a clean $/MB price. Bars use a log scale.</p>
    {cost_rows}
    <p><strong>Range: ${r['totals'][0]:,.2f} to
    ${r['totals'][-1]:,.2f}.</strong> Synthesis is nearly all of it.</p>
    <p>Write time: ~{r['minutes']:,.1f} minutes at today's
    ~100 MB/day (batch setup extra).</p>
  </section>

  <section>
    <h2>Lifetime</h2>
    <div class="grid">
      <div class="stat"><b>3-5 years</b>
        <span>hard disk, then it needs recopying</span></div>
      <div class="stat"><b>centuries</b>
        <span>DNA kept cold and dry</span></div>
    </div>
    <p>DNA is for archives, not everyday storage &mdash; cost and write
    speed rule it out today.</p>
  </section>

  <footer>Simulation by Radhakrishan. No real DNA was made.</footer>
</main>
</body>
</html>
"""
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)


def main():
    ap = argparse.ArgumentParser(description="DNA storage report card")
    ap.add_argument("file", nargs="?",
                    default=os.path.join(os.path.dirname(__file__),
                                         "examples", "sample_photo.png"))
    ap.add_argument("--trials", type=int, default=5)
    ap.add_argument("--html", default="report.html",
                    help="where to write the HTML report "
                         "(default: report.html)")
    ap.add_argument("--no-html", action="store_true",
                    help="terminal output only, no HTML report")
    args = ap.parse_args()
    if not os.path.isfile(args.file):
        print(f"File not found: {args.file}")
        return 1
    data = open(args.file, "rb").read()
    if not data:
        print("File is empty, nothing to store.")
        return 1

    size = len(data)
    prepared = prepare(data)
    k = math.ceil(len(prepared) / dna.SEGMENT)
    redundancy = redundancy_for(k)
    n_strands = math.ceil(k * (1 + redundancy))
    bases = n_strands * dna.STRAND_NT
    density = size * 8 / bases

    print("=" * 62)
    print("DNA STORAGE REPORT CARD")
    print("=" * 62)
    print(f"File        : {os.path.basename(args.file)} ({kind_of(args.file)})")
    print(f"Size        : {size:,} bytes")
    print(f"Design      : {COVERAGE}x coverage, {redundancy:.0%} redundancy, "
          f"{PROFILE} errors, {DROPOUT:.0%} dropout")
    print()
    print(f"Strands     : {n_strands:,} x {dna.STRAND_NT} bases "
          f"(primer {dna.PRIMER_LEN} + index {dna.INDEX_NT} + "
          f"payload {dna.PAYLOAD_NT} + CRC {dna.CRC_NT} + "
          f"primer {dna.PRIMER_LEN})")
    print(f"Total bases : {bases:,}")
    print(f"Net density : {density:.2f} bits/base, primers counted "
          f"({size * 8 / (n_strands * dna.INNER_NT):.2f} if you hide them)")
    print(f"Overhead    : {bases / (size * 4):.2f}x vs the 2 bits/base limit")
    print()

    report = {
        "filename": os.path.basename(args.file), "kind": kind_of(args.file),
        "size": size, "redundancy": redundancy, "n_strands": n_strands,
        "bases": bases, "density": density,
        "density_hidden": size * 8 / (n_strands * dna.INNER_NT),
        "overhead": bases / (size * 4), "real": size <= MAX_REAL_BYTES,
    }

    if size <= MAX_REAL_BYTES:
        trials = max(1, args.trials)
        print(f"Running the full simulation {trials} times "
              f"(encode, errors, dropout, decode)...")
        passed, drops, strands, stats = simulate(prepared, trials)
        report.update(passed=passed, trials=trials, droplets=drops,
                      strands_total=len(strands), needed=k,
                      accept_rate=stats["accept_rate"],
                      first_strand=strands[0][:60])
        print(f"Recovered   : {passed}/{trials} trials, byte-for-byte exact")
        print(f"Droplets    : {drops:.1f} of {len(strands)} strands "
              f"(needed {k})")
        print(f"Screening   : {stats['accept_rate']:.1%} of candidate "
              f"strands passed GC/homopolymer checks")
        print(f"First strand: {strands[0][:60]}...")
        print("Few trials, so treat the rate as an estimate. "
              "Use --trials for more.")
    else:
        print("File is large, so this is a scaling estimate, not a run.")
        print("Basis: at K=128 this design recovered 30/30 trials. "
              "No recovery rate is claimed for this file.")
    print()

    read_bases = bases * (dna.INNER_NT / dna.STRAND_NT) * COVERAGE
    print("Cost to make real DNA (range, price assumptions vary):")
    totals = []
    for synth_price, seq_price in PRICES:
        total = bases * synth_price + read_bases / 1e9 * seq_price
        totals.append(total)
        print(f"  synthesis ${synth_price:g}/base + sequencing "
              f"${seq_price}/Gb : ${total:,.2f}")
    print(f"Range       : ${totals[0]:,.2f} to ${totals[-1]:,.2f}. "
          f"Synthesis is nearly all of it.")
    minutes = size / (100 * 1024 * 1024) * 24 * 60
    print(f"Write time  : ~{minutes:,.1f} minutes at today's "
          f"~100 MB/day (batch setup extra)")
    print()
    print("Lifetime    : a hard disk lasts 3-5 years and needs recopying;")
    print("              DNA kept cold and dry can last centuries.")
    print("              DNA is for archives, not everyday storage --")
    print("              cost and write speed rule it out today.")
    print()
    print("Simulation by Radhakrishan. No real DNA was made.")

    if not args.no_html:
        report.update(totals=totals, minutes=minutes)
        try:
            write_html_report(report, args.html)
            print(f"HTML report : {args.html} (open it in a browser)")
        except OSError as e:
            print(f"HTML report : could not write {args.html} ({e})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
