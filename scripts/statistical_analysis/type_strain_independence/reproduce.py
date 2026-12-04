"""Run the frozen audit offline, starting at the containing directory."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def digest(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "results")
    output = parser.parse_args().output.resolve()
    if output.exists():
        parser.error("Choose a new output directory to preserve previous results")
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        with (ROOT / name).open("rb") as stream:
            if digest(stream) != expected:
                raise ValueError(f"Bundle checksum mismatch: {name}")
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    import audit
    from check_curation import check
    check(ROOT)
    import pandas as pd
    print(f"Python {sys.version.split()[0]}, SQLite {sqlite3.sqlite_version}", flush=True)
    frozen = ROOT / "inputs/repository/data"
    evidence = ROOT / "evidence"
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        for dump in (evidence / "sources").glob("*.dmp.gz"):
            with gzip.open(dump, "rb") as src, (tmp / dump.stem).open("wb") as dst:
                shutil.copyfileobj(src, dst)
        audit.make_curation(frozen/"ncbi_assembly_metadata_key_columns_30495.tsv",
                            frozen/"final_clean_taxonomy_30495_UPDATED.tsv", tmp,
                            evidence/"sources/datasets_snapshot.jsonl.gz", tmp)
        for name in ("endpoint_evidence.tsv", "verified_distinct.tsv"):
            with gzip.open(evidence/(name+".gz"), "rb") as reference, (tmp/name).open("rb") as result:
                if digest(reference) != digest(result):
                    raise ValueError(f"Registry-derived evidence differs: {name}")
    output.mkdir(parents=True)
    with (output/"verification.log").open("w") as log:
        subprocess.run([sys.executable, str(ROOT/"audit.py"), "--frozen", str(frozen),
                        "--scores", str(ROOT/"inputs/scores"), "--output", str(output)],
                       stdout=log, check=True)
    master = "type_strain_independence_master.tsv"
    with (ROOT/"expected"/master).open("rb") as expected, (output/master).open("rb") as got:
        if digest(expected) != digest(got):
            raise ValueError("Regenerated accession-level master differs from reference")
    scores = output/"scenario_scratch.tsv"
    reader = dict(sep="\t")
    pd.testing.assert_frame_equal(pd.read_csv(scores, **reader),
                                  pd.read_csv(ROOT/"expected/performance.tsv", **reader),
                                  rtol=1e-10, atol=1e-12)
    import math
    def compare(a, b):
        if isinstance(a, dict) and isinstance(b, dict):
            return a.keys()==b.keys() and all(compare(a[k], b[k]) for k in a)
        if isinstance(a, float) and isinstance(b, (float,int)):
            return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-12)
        return a==b
    if not compare(json.loads((output/"estimates.json").read_text()),
                   json.loads((ROOT/"expected/fastani_contrasts.json").read_text())):
        raise ValueError("FastANI contrast summary differs")
    scores.rename(output/"performance.tsv")
    print("PASS: source hashes, registry replay, pair master, performance, contrasts and independent SQL checks.")


if __name__ == "__main__":
    main()
