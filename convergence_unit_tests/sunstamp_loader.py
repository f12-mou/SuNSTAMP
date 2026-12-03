"""Load the ORIGINAL SuNSTAMP update functions without running the analysis pipeline.

The SuNSTAMP scripts (`nmf_final_2.py`, `new_supervised_final_run.py`) define the
multiplicative-update functions at module level but also execute the full biological
pipeline on import (argument parsing, SLURM environment variables, reading `../data/*.csv`).
They therefore cannot be imported directly.

This loader parses the original source file with `ast`, extracts only the required
function definitions and the `EPSILON` constant **verbatim**, and compiles them with the
original file name and line numbers. No line of the original code is rewritten, and no
SuNSTAMP file is modified. Module-level names that the functions read at call time
(`LAMBDA`, `global_mask_matrix`) are supplied by the caller through the returned namespace.
"""
from __future__ import annotations

import ast
import hashlib
import numbers
import os
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import scipy.sparse
from scipy import linalg

HERE = Path(__file__).resolve().parent

# Functions copied verbatim (by AST) from the original script.
FUNCTIONS = [
    "safe_sparse_dot",
    "squared_norm",
    "norm",
    "trace_dot",
    "_beta_loss_to_float",
    "_beta_divergence",
    "frobenius_norm_first_column",
    "check_random_state",
    "_initialize_nmf",
    "_multiplicative_update_w",
    "_multiplicative_update_h",
    "_fit_multiplicative_update",
]
CONSTANTS = ["EPSILON"]

# Reference script: the one that produced every reported SuNSTAMP model (final fits).
REFERENCE_SCRIPT = "SuNSTAMP-AD/replicate_13_1/src/new_supervised_final_run.py"
# All copies whose update code is compared against the reference.
SCRIPT_NAMES = ("nmf_final_2.py", "new_supervised_final_run.py")


def find_sunstamp_root() -> Path:
    """Locate the SuNSTAMP repository root (the folder containing SuNSTAMP-AD/ and SuNSTAMP-MI/).

    Search order:
      1. environment variable SUNSTAMP_ROOT;
      2. the parent of this folder (layout after placing `convergence_unit_tests/` in the repo root);
      3. a sibling folder named `SuNSTAMP` (layout of a workspace containing the repo as a subfolder).
    """
    candidates = []
    if os.environ.get("SUNSTAMP_ROOT"):
        candidates.append(Path(os.environ["SUNSTAMP_ROOT"]))
    candidates += [HERE.parent, HERE.parent / "SuNSTAMP"]
    for c in candidates:
        if (c / REFERENCE_SCRIPT).is_file():
            return c.resolve()
    raise FileNotFoundError(
        "Could not find the SuNSTAMP source tree. Place `convergence_unit_tests/` in the root of the "
        "SuNSTAMP repository, or set SUNSTAMP_ROOT to the repository root. Looked in: "
        + ", ".join(str(c) for c in candidates)
    )


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@dataclass
class LoadedSource:
    path: Path
    relpath: str
    sha256: str
    namespace: dict
    line_ranges: dict = field(default_factory=dict)  # name -> (first_line, last_line) in the original file
    segments: dict = field(default_factory=dict)  # name -> exact source text

    def set_lambda(self, lam: float) -> None:
        """The original update/diagnostic functions read the module-level global LAMBDA."""
        self.namespace["LAMBDA"] = float(lam)

    def set_mask(self, shape) -> None:
        """The original diagnostics read the module-level global_mask_matrix (all ones in final fits)."""
        self.namespace["global_mask_matrix"] = np.ones(shape)

    def __getattr__(self, name):  # convenient access: src._multiplicative_update_w
        ns = self.__dict__.get("namespace", {})
        if name in ns:
            return ns[name]
        raise AttributeError(name)


def _base_namespace() -> dict:
    # Names the extracted functions reference, bound exactly as in the original scripts'
    # imports (`import numpy as np`, `from numpy import sqrt`, `from scipy import linalg, sparse`,
    # `import numbers`, `import time`). The original top-level import lines are NOT executed:
    # `new_supervised_final_run.py` imports `numpy.product`, which no longer exists in NumPy >= 2.0
    # and is not used by any of the extracted functions.
    return {
        "__name__": "sunstamp_original",
        "np": np,
        "sqrt": np.sqrt,
        "sparse": scipy.sparse,
        "sp": scipy.sparse,
        "linalg": linalg,
        "numbers": numbers,
        "time": time,
        "LAMBDA": None,
        "global_mask_matrix": None,
        "global_reverse_mask_matrix": None,
    }


def load(relpath: str = REFERENCE_SCRIPT, root: Path | None = None) -> LoadedSource:
    root = root or find_sunstamp_root()
    path = (root / relpath).resolve()
    text = path.read_text(encoding="utf-8")
    tree = ast.parse(text, filename=str(path))
    lines = text.splitlines()

    wanted = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in FUNCTIONS:
            wanted[node.name] = node
        elif isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id in CONSTANTS for t in node.targets
        ):
            wanted[node.targets[0].id] = node
    missing = [n for n in FUNCTIONS + CONSTANTS if n not in wanted]
    if missing:
        raise RuntimeError(f"{path}: definitions not found: {missing}")

    ns = _base_namespace()
    order = CONSTANTS + FUNCTIONS
    module = ast.Module(body=[wanted[n] for n in order], type_ignores=[])
    exec(compile(module, filename=str(path), mode="exec"), ns)

    src = LoadedSource(path=path, relpath=relpath, sha256=sha256(path), namespace=ns)
    for n in order:
        node = wanted[n]
        src.line_ranges[n] = (node.lineno, node.end_lineno)
        src.segments[n] = "\n".join(lines[node.lineno - 1 : node.end_lineno])
    return src


def all_copies(root: Path | None = None) -> list[str]:
    """Relative paths of every nmf_final_2.py / new_supervised_final_run.py in the repository."""
    root = root or find_sunstamp_root()
    out = []
    for name in SCRIPT_NAMES:
        for p in sorted(root.rglob(name)):
            if ".git" in p.parts:
                continue
            out.append(p.relative_to(root).as_posix())
    return out
