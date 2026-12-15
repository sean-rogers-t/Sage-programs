"""Replay the exceptional monodromy computations under SageMath.

From borel run sage -python tools/verify_exceptional_monodromy.py.
No search or msolve is needed. The printed summary covers computations,
not the surrounding proofs or every pre-existing dependency.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from sage.env import SAGE_VERSION

TOOLS = Path(__file__).resolve().parent
ROOT = TOOLS.parent
CHECKS = (
    "check_g2_critical_curve",
    "check_g2_cayley_monodromy",
    "check_exceptional_gauss",
    "check_cross_facet_normals",
    "audit_exceptional_gauss_euclidean",
    "check_e8_adjoint_torus_degree",
    "check_f4_arithmetic_witnesses",
    "check_e6_inverse_monodromy",
    "audit_e6_inverse_arithmetic",
    "check_e6_facet_gluing",
    "audit_e6_facet_gluing",
    "check_exceptional_central_lifts",
    "check_e7_facet_monodromy",
    "audit_e7_facet_independent",
)


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def main():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Use Python with assertions enabled.")
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), OPENBLAS_NUM_THREADS="1")
    paths = [TOOLS / (name + ".py") for name in CHECKS]
    for path in paths:
        print("Running", path.name, file=sys.stderr, flush=True)
        subprocess.run([sys.executable, str(path)], cwd=ROOT, env=env, check=True,
                       stdout=sys.stderr)
    files = paths + [Path(__file__).resolve(), TOOLS / "exceptional_inverse_witness.py",
                     TOOLS / "f4_arithmetic_witnesses.json",
                     ROOT / "src/sage_borel/data/e6_geometry.json"]
    files.extend(sorted((TOOLS / "exceptional_inverse_witnesses").glob("*.json")))
    print(json.dumps(dict(result="passed", sage_version=SAGE_VERSION,
                          checks=CHECKS, scope="Finite checks only. See EXCEPTIONAL_ADJOINT_MONODROMY.md for proofs and dependencies.",
                          selected_sha256={p.relative_to(ROOT).as_posix():digest(p) for p in files}),
                     indent=2))


if __name__ == "__main__":
    main()
