#!/usr/bin/env python3
"""
resource_guard.py
=================
Shared CPU & RAM resource-enforcement helper for all pipeline scripts.
Reads compute limits from config/config.yaml and enforces:
  1. CPU thread cap (OMP_NUM_THREADS <= max_cpus, BLAS threads = 1).
  2. Application-level IQ-TREE 3 memory cap (-mem <iqtree_mem_gb>G).
  3. Hard OS-level virtual memory cap via resource.setrlimit(RLIMIT_AS)
     so no child process can ever exhaust host RAM or trigger a system OOM.
"""

from __future__ import annotations

import os
import resource
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import yaml


def load_compute_limits(config_path: Path = Path("config/config.yaml")) -> Tuple[int, int, int]:
    """Return (max_cpus, max_ram_gb, iqtree_mem_gb) configured in config/config.yaml."""
    with open(config_path) as fh:
        cfg = yaml.safe_load(fh)
    comp = cfg.get("compute", {})
    max_cpus = max(1, int(comp.get("max_cpus", 10)))
    max_ram_gb = max(4, int(comp.get("max_ram_gb", 24)))
    iqtree_mem_gb = max(2, min(int(comp.get("iqtree_mem_gb", 20)), max_ram_gb - 2))
    return max_cpus, max_ram_gb, iqtree_mem_gb


def low_prio_env(max_cpus: int) -> Dict[str, str]:
    """Environment dict pinning OpenMP and BLAS threads cleanly."""
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(max_cpus)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    return env


def make_ram_limiter(max_ram_gb: int) -> Callable[[], None]:
    """Return a subprocess preexec_fn imposing a hard RLIMIT_AS memory ceiling."""
    limit_bytes = int(max_ram_gb) * (1024 ** 3)

    def _apply_limit() -> None:
        try:
            soft, hard = resource.getrlimit(resource.RLIMIT_AS)
            new_hard = limit_bytes if hard == resource.RLIM_INFINITY else min(limit_bytes, hard)
            resource.setrlimit(resource.RLIMIT_AS, (new_hard, new_hard))
        except Exception:
            pass

    return _apply_limit


def iqtree_mem_args(iqtree_mem_gb: int) -> List[str]:
    """Return IQ-TREE 3 native memory-saving cap flags."""
    return ["-mem", f"{iqtree_mem_gb}G"]
