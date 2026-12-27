#!/usr/bin/env python3
"""Run or import the historical scripts, unmodified, on a CPU.

Most historical scripts import CuPy and need an NVIDIA GPU. This helper installs
NumPy under the name ``cupy`` and applies two source substitutions in memory:
``.get()`` (GPU-to-host copy) is dropped, and the author's scratch output path
``/home/claude/`` is redirected to the working directory. Files on disk are never
edited. Outputs go to ``.legacy-output/`` (ignored by Git), so committed historical
artifacts are not overwritten.

    python scripts/legacy_cpu.py wct_knot_spectrum.py
    python scripts/legacy_cpu.py archive/wct_protein_spectral.py 1CRN.pdb
"""
import os
import shutil
import sys
import types
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def install_shim():
    m = types.ModuleType("cupy")
    m.__dict__.update({k: getattr(np, k) for k in dir(np) if not k.startswith("__")})
    m.asnumpy = np.asarray
    if not hasattr(np, "trapz"):
        m.trapz = np.trapezoid
    runtime = types.SimpleNamespace(
        deviceSynchronize=lambda: None, getDevice=lambda: "CPU (NumPy shim)"
    )
    m.cuda = types.SimpleNamespace(runtime=runtime)
    sys.modules["cupy"] = m


def load(script, name="legacy"):
    """Execute a historical script and return it as a module."""
    install_shim()
    path = ROOT / script
    source = path.read_text(encoding="utf-8")
    source = source.replace(".get()", "").replace("/home/claude/", "./")
    module = types.ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module  # dataclasses look their module up by name
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


def main():
    if len(sys.argv) < 2 or not (ROOT / sys.argv[1]).is_file():
        sys.exit(__doc__)
    script = sys.argv[1]
    work = ROOT / ".legacy-output"
    work.mkdir(exist_ok=True)
    for pdb in ROOT.glob("*.pdb"):
        shutil.copy(pdb, work)
    for extra in ("wct_results.csv",):
        shutil.copy(ROOT / extra, work)
    sys.path[:0] = [str(ROOT)]
    os.chdir(work)
    sys.argv = sys.argv[1:]
    load(script, "__main__")


if __name__ == "__main__":
    main()
