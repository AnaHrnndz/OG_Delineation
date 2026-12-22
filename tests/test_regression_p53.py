"""
End-to-end regression test on the P53 gene tree (data/P53.fa.nw).

It runs the full pipeline with default parameters and checks that:
  1. the outputs are identical to the reference stored in tests/expected/p53/
     (OGD output is deterministic, so files are compared as they are);
  2. the biological expectation holds: the two vertebrate duplications give
     three OGs at Vertebrata (7742), one per paralog (TP53, TP63, TP73), each
     with a single human sequence (Gabaldón 2008, Genome Biol 9:235, fig. 1).

ogs_info.tsv, seq2ogs.tsv and nodes_info.tsv are stored in full, so a failure
shows what changed. The larger files (pairs, strict pairs, seq2ogs.jsonl, annotated tree)
are checked by line count and sha256 (manifest.json).

The reference depends on the taxonomy database: it was generated with the
database named in manifest.json. Run from the repository root:

    OGD_TAXONOMY_DB=/path/to/eggX_taxa.sqlite python -m unittest tests.test_regression_p53 -v

Without OGD_TAXONOMY_DB the test is skipped. After an intended change in the
results, regenerate the reference and review the diff before committing:

    OGD_UPDATE_EXPECTED=1 OGD_TAXONOMY_DB=... python -m unittest tests.test_regression_p53
"""

import difflib
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TREE = REPO / "data" / "P53.fa.nw"
EXPECTED = REPO / "tests" / "expected" / "p53"
MANIFEST = EXPECTED / "manifest.json"

DB_ENV = "OGD_TAXONOMY_DB"
UPDATE_ENV = "OGD_UPDATE_EXPECTED"

PREFIX = "P53"
FULL_FILES = ["ogs_info.tsv", "seq2ogs.tsv", "nodes_info.tsv"]
HASHED_FILES = ["seq2ogs.jsonl", "pairs.tsv", "strict_pairs.tsv", "tree_annot.nw"]

VERTEBRATA = "7742"
HUMAN = "9606"
# Human paralogs expected in the three Vertebrata OGs (Ensembl protein ids).
EXPECTED_HUMAN_PARALOGS = {
    "9606.ENSP00000269305",  # TP53
    "9606.ENSP00000264731",  # TP63
    "9606.ENSP00000367545",  # TP73
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _count_lines(path: Path) -> int:
    with open(path, "rb") as f:
        return sum(1 for _ in f)


def _git_commit() -> str:
    try:
        out = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, check=True)
        return out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


@unittest.skipUnless(os.environ.get(DB_ENV), f"set {DB_ENV} to the taxonomy database to run this test")
class TestRegressionP53(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.db = Path(os.environ[DB_ENV])
        if not cls.db.is_file():
            raise unittest.SkipTest(f"{DB_ENV}={cls.db} is not a file")

        cls._tmp = tempfile.TemporaryDirectory(prefix="ogd_p53_")
        cls.out = Path(cls._tmp.name)
        cmd = [sys.executable, "-m", "ogd",
               "--tree", str(TREE),
               "--user_taxonomy", str(cls.db),
               "--output_path", str(cls.out)]
        run = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
        if run.returncode != 0:
            cls._tmp.cleanup()
            raise RuntimeError(f"OGD failed (exit {run.returncode}):\n{run.stderr[-3000:]}")

        if os.environ.get(UPDATE_ENV):
            cls._update_expected()

        cls.manifest = json.loads(MANIFEST.read_text())

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    @classmethod
    def _update_expected(cls):
        EXPECTED.mkdir(parents=True, exist_ok=True)
        for name in FULL_FILES:
            (EXPECTED / f"{PREFIX}.{name}").write_bytes((cls.out / f"{PREFIX}.{name}").read_bytes())
        import ete4
        manifest = {
            "generated_with": {
                "commit": _git_commit(),
                "taxonomy_db": cls.db.name,
                "ete4": ete4.__version__ if hasattr(ete4, "__version__") else "unknown",
                "parameters": "defaults",
            },
            "files": {
                name: {"lines": _count_lines(cls.out / f"{PREFIX}.{name}"),
                       "sha256": _sha256(cls.out / f"{PREFIX}.{name}")}
                for name in HASHED_FILES
            },
        }
        MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n")

    def _db_note(self) -> str:
        ref_db = self.manifest["generated_with"]["taxonomy_db"]
        if ref_db != self.db.name:
            return f" (note: reference generated with {ref_db}, this run used {self.db.name})"
        return ""

    # --- 1. Same outputs as the reference -----------------------------------

    def test_full_outputs_unchanged(self):
        for name in FULL_FILES:
            with self.subTest(file=name):
                expected = (EXPECTED / f"{PREFIX}.{name}").read_text().splitlines()
                observed = (self.out / f"{PREFIX}.{name}").read_text().splitlines()
                if expected != observed:
                    diff = list(difflib.unified_diff(expected, observed, "expected", "observed", lineterm="", n=0))
                    shown = "\n".join(line[:200] for line in diff[:40])
                    self.fail(f"{name} differs from the reference{self._db_note()}:\n{shown}")

    def test_hashed_outputs_unchanged(self):
        for name, ref in self.manifest["files"].items():
            with self.subTest(file=name):
                path = self.out / f"{PREFIX}.{name}"
                self.assertEqual(_count_lines(path), ref["lines"],
                                 f"{name}: number of lines changed{self._db_note()}")
                self.assertEqual(_sha256(path), ref["sha256"],
                                 f"{name}: content changed{self._db_note()}")

    # --- 2. Biological expectation --------------------------------------------

    def test_three_vertebrate_paralog_ogs(self):
        lines = (self.out / f"{PREFIX}.ogs_info.tsv").read_text().splitlines()
        header = lines[0].lstrip("#").split("\t")
        rows = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
        vert_ogs = [r for r in rows if r["Lca_Dup"] == VERTEBRATA]

        self.assertEqual(len(vert_ogs), 3, "expected 3 OGs from duplications at Vertebrata (p53, p63, p73)")

        humans = []
        for og in vert_ogs:
            og_humans = [s for s in og["Seqs"].split(",") if s.split(".", 1)[0] == HUMAN]
            self.assertEqual(len(og_humans), 1, f"{og['OG_name']} should contain exactly one human sequence")
            humans.extend(og_humans)

        self.assertEqual(set(humans), EXPECTED_HUMAN_PARALOGS)


if __name__ == "__main__":
    unittest.main()
