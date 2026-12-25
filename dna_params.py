"""Loader/validator for dna_storage_params.json (Version 6).

Author: Radhakrishan. Laptop simulation only.

Usage:
    from dna_params import load_params, net_density_bits_per_nt
    params = load_params()                      # defaults, validated
    profile = params["error_profiles"]["nanopore_like"]
    density = net_density_bits_per_nt(params)   # primers counted

Every parameter in the JSON carries a "basis" (source / assumption / design)
so a modelling guess is never quoted as a measured number.
"""

from __future__ import annotations

import json
import os
from typing import Any, Dict

__all__ = ["load_params", "flatten_defaults", "net_density_bits_per_nt", "validate"]

_DEFAULT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dna_storage_params.json")


def load_params(path: str = _DEFAULT_PATH) -> Dict[str, Any]:
    """Load the parameter file and validate it before returning."""
    with open(path, "r", encoding="utf-8") as fh:
        params = json.load(fh)
    validate(params)
    return params


def _iter_entries(node: Any, trail: str = ""):
    if isinstance(node, dict):
        if "default" in node:
            yield trail, node
        else:
            for key, value in node.items():
                if not key.startswith("_"):
                    yield from _iter_entries(value, f"{trail}.{key}" if trail else key)


def validate(params: Dict[str, Any]) -> None:
    """Fail loudly on a malformed parameter file instead of simulating garbage."""
    for name, entry in _iter_entries(params):
        if "basis" not in entry:
            raise ValueError(f"parameter {name!r} has no 'basis' (source/assumption/design)")
        sweep = entry.get("sweep")
        default = entry.get("default")
        if sweep is not None and isinstance(default, (int, float)):
            lo, hi = sweep
            if not lo <= default <= hi:
                raise ValueError(f"parameter {name!r} default {default} outside sweep [{lo}, {hi}]")
    strand = params["strand"]
    if strand["gc_min"]["default"] >= strand["gc_max"]["default"]:
        raise ValueError("gc_min must be below gc_max")
    for profile_name, profile in params["error_profiles"].items():
        if profile_name.startswith("_") or not isinstance(profile, dict):
            continue
        if "default" in profile:  # raw_synthesis_error_total leaf
            continue
        total = sum(channel["default"] for channel in profile.values())
        if total >= 0.5:
            raise ValueError(f"error profile {profile_name!r} total rate {total:.2%} is implausible")


def flatten_defaults(params: Dict[str, Any]) -> Dict[str, Any]:
    """{'strand.payload_bytes': 32, ...} — handy for run logs and sweeps."""
    return {name: entry["default"] for name, entry in _iter_entries(params)}


def net_density_bits_per_nt(params: Dict[str, Any]) -> float:
    """Net density with primers and redundancy counted — the honest number.

    net = payload_bits / (total_strand_nt * (1 + outer_redundancy))
    """
    payload_bits = params["strand"]["payload_bytes"]["default"] * 8
    total_nt = params["strand"]["total_length_nt"]["default"]
    redundancy = params["codec"]["outer_redundancy"]["default"]
    return payload_bits / (total_nt * (1 + redundancy))
