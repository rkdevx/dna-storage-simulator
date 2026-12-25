"""Cost dashboard generator for the DNA storage simulation.

Reads dna_storage_params.json (inputs live in one place) and writes a
standalone cost_dashboard.html that opens in any browser for a demo.

Design rules:
- No headline number: every cost is shown as a range across the sweep.
- Synthesis $/base is a scenario sweep, not a vendor quote.
- Net density counts primers and redundancy (honest accounting).
- Tape comparison uses the published anchors: DNA ~100 MB/day write
  throughput vs tape ~400 MB/second.

Usage:  python3 cost_dashboard.py   ->  cost_dashboard.html
"""

from __future__ import annotations

import json
import os

from dna_params import load_params, net_density_bits_per_nt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "cost_dashboard.html")
MB_BITS = 8_000_000  # 1 MB = 10^6 bytes


def bases_per_mb(params) -> float:
    """Synthesised nucleotides needed to store 1 MB, overhead included."""
    return MB_BITS / net_density_bits_per_nt(params)


def stored_cost_range(params):
    """$/MB stored across the synthesis $/base log sweep."""
    lo_exp, hi_exp = params["cost"]["synthesis_usd_per_base"]["sweep_log10"]
    bases = bases_per_mb(params)
    return [(10 ** e, bases * 10 ** e) for e in range(lo_exp, hi_exp + 1)]


def read_cost_range(params, sequencing_usd_per_gb=10.0):
    """$/MB read across the coverage sweep at a stated sequencing price.

    The sequencing price is an explicit assumption input, shown on the
    dashboard, because the config deliberately carries no single number.
    """
    lo, hi = params["coverage"]["mean_depth"]["sweep"]
    bases = bases_per_mb(params)
    return [
        (depth, bases * depth / 1e9 * sequencing_usd_per_gb)
        for depth in (lo, params["coverage"]["mean_depth"]["default"], hi)
    ]


def write_time_table(params):
    """Write time by file size: DNA anchor vs tape anchor."""
    dna_mb_per_day = params["cost"]["write_throughput_mb_per_day"]["default"]
    tape_mb_per_sec = 400
    rows = []
    for label, mb in [("1 MB", 1), ("100 MB", 100), ("1 GB", 1_000), ("1 TB", 1_000_000)]:
        rows.append((label, mb / dna_mb_per_day, mb / tape_mb_per_sec))
    return rows


def fmt_money(value: float) -> str:
    if value >= 1000:
        return f"${value:,.0f}"
    if value >= 1:
        return f"${value:,.2f}"
    return f"${value:.4f}"


def fmt_days(days: float) -> str:
    if days >= 365:
        return f"{days / 365:,.1f} years"
    if days >= 1:
        return f"{days:,.1f} days"
    if days * 24 >= 1:
        return f"{days * 24:,.1f} hours"
    return f"{days * 24 * 60:,.0f} minutes"


def fmt_seconds(seconds: float) -> str:
    if seconds >= 3600:
        return f"{seconds / 3600:,.1f} hours"
    if seconds >= 60:
        return f"{seconds / 60:,.1f} minutes"
    return f"{seconds:,.2f} seconds"


def build_html(params) -> str:
    density = net_density_bits_per_nt(params)
    bases = bases_per_mb(params)
    stored = stored_cost_range(params)
    read = read_cost_range(params)
    times = write_time_table(params)
    redundancy = params["codec"]["outer_redundancy"]
    coverage = params["coverage"]["mean_depth"]
    latency = params["cost"]["read_latency_hours"]

    stored_rows = "\n".join(
        f"<tr><td>${per_base:g} / base</td><td>{fmt_money(cost)} / MB</td></tr>"
        for per_base, cost in stored
    )
    read_rows = "\n".join(
        f"<tr><td>{depth:g}x coverage</td><td>{fmt_money(cost)} / MB</td></tr>"
        for depth, cost in read
    )
    time_rows = "\n".join(
        f"<tr><td>{label}</td><td>{fmt_days(dna_days)}</td><td>{fmt_seconds(tape_sec)}</td></tr>"
        for label, dna_days, tape_sec in times
    )
    config_json = json.dumps(
        {
            "net_density_bits_per_nt": round(density, 3),
            "bases_per_mb": round(bases),
            "outer_redundancy": redundancy,
            "coverage": coverage,
        },
        indent=2,
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>DNA Storage Cost Dashboard</title>
<style>
  body {{ font-family: system-ui, sans-serif; margin: 2rem auto; max-width: 880px; padding: 0 1rem; color: #1a1a2e; }}
  h1 {{ font-size: 1.6rem; }} h2 {{ font-size: 1.15rem; margin-top: 2rem; }}
  .note {{ background: #fff3cd; border-left: 4px solid #e0a800; padding: .7rem 1rem; }}
  .cards {{ display: flex; gap: 1rem; flex-wrap: wrap; }}
  .card {{ flex: 1 1 200px; background: #f4f6fb; border-radius: 10px; padding: 1rem; }}
  .card .big {{ font-size: 1.35rem; font-weight: 700; }}
  table {{ border-collapse: collapse; width: 100%; margin-top: .5rem; }}
  th, td {{ border-bottom: 1px solid #ddd; padding: .45rem .6rem; text-align: left; }}
  pre {{ background: #f4f6fb; padding: 1rem; overflow-x: auto; border-radius: 10px; }}
</style>
</head>
<body>
<h1>DNA Storage Cost Dashboard</h1>
<p class="note"><strong>No headline number.</strong> Every cost below is a range across
the parameter sweep in <code>dna_storage_params.json</code>. Synthesis $/base is a
scenario sweep, not a vendor quote — no vendor publishes a clean $/MB price.</p>

<div class="cards">
  <div class="card"><div>Net density (primers counted)</div>
    <div class="big">{density:.3f} bits/nt</div>
    <div>{bases:,.0f} synthesised bases per MB</div></div>
  <div class="card"><div>$/MB stored (range)</div>
    <div class="big">{fmt_money(stored[0][1])} – {fmt_money(stored[-1][1])}</div>
    <div>across synthesis $10<sup>-4</sup>–$10<sup>-1</sup> / base</div></div>
  <div class="card"><div>$/MB read (range)</div>
    <div class="big">{fmt_money(read[0][1])} – {fmt_money(read[-1][1])}</div>
    <div>coverage {read[0][0]:g}x–{read[-1][0]:g}x, sequencing $10/Gb assumed</div></div>
  <div class="card"><div>Read latency</div>
    <div class="big">{latency['sweep'][0]:g}–{latency['sweep'][1]:g} hours</div>
    <div>deep-cold archive, not random-access disk</div></div>
</div>

<h2>$/MB stored — synthesis cost sweep</h2>
<table><tr><th>Synthesis price (scenario)</th><th>Cost to store</th></tr>
{stored_rows}</table>

<h2>$/MB read — coverage sweep</h2>
<p>Effective read cost = sequencing price x coverage depth. Sequencing price
here is an explicit assumption input ($10/Gb); change it in the generator.</p>
<table><tr><th>Coverage</th><th>Cost to read</th></tr>
{read_rows}</table>

<h2>Write time — DNA vs tape</h2>
<p>Anchors: DNA write throughput ~100 MB/day (SNIA/DDSA June 2025 review);
tape ~400 MB/second. The 1 TB/day figure sometimes quoted was the IARPA MIST
target, not a demonstrated result.</p>
<table><tr><th>File size</th><th>DNA at 100 MB/day</th><th>Tape at 400 MB/s</th></tr>
{time_rows}</table>

<h2>Inputs (from dna_storage_params.json)</h2>
<pre>{config_json}</pre>
<p>Outer redundancy default {redundancy['default']:.0%} (sweep
{redundancy['sweep'][0]:.0%}–{redundancy['sweep'][1]:.0%}); coverage default
{coverage['default']:g}x (sweep {coverage['sweep'][0]:g}x–{coverage['sweep'][1]:g}x).
Regenerate after editing the config: <code>python3 cost_dashboard.py</code></p>
</body>
</html>
"""


def main() -> None:
    params = load_params()
    html = build_html(params)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(html)
    print(f"wrote {OUT}")
    print(f"net density {net_density_bits_per_nt(params):.3f} bits/nt, "
          f"{bases_per_mb(params):,.0f} bases/MB")
    stored = stored_cost_range(params)
    print(f"$/MB stored range {fmt_money(stored[0][1])} - {fmt_money(stored[-1][1])}")


if __name__ == "__main__":
    main()
