#!/usr/bin/env python3
"""Regression tests for DarkEpi data bundle, manifest, frontend syntax/labels, and local API."""
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import unittest
from collections import Counter
from http.server import ThreadingHTTPServer
from urllib.request import urlopen

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class TestDarkEpi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(DATA, "epitopes.json"), encoding="utf-8") as f:
            cls.eps = json.load(f)
        with open(os.path.join(DATA, "manifest.json"), encoding="utf-8") as f:
            cls.manifest = json.load(f)
        with open(os.path.join(DATA, "prosit_mirrors.json"), encoding="utf-8") as f:
            cls.mirrors = json.load(f)
        with open(os.path.join(DATA, "hla_pop_freqs.json"), encoding="utf-8") as f:
            cls.hla = json.load(f)
        with gzip.open(os.path.join(DATA, "expr_profiles.json.gz"), "rt", encoding="utf-8") as f:
            cls.expr = json.load(f)
        with open(os.path.join(DATA, "targets.json"), encoding="utf-8") as f:
            cls.targets = json.load(f)

    def test_unique_ids_and_shared_peptides(self):
        self.assertEqual(len(self.eps), 358)
        ids = [e["id"] for e in self.eps]
        self.assertEqual(len(ids), len(set(ids)), "Every peptide-source pair must have a unique id")
        pep_counts = Counter(e["pep"] for e in self.eps)
        self.assertEqual(len(pep_counts), 342)
        self.assertEqual(dict(sorted(Counter(pep_counts.values()).items())), {1: 333, 2: 4, 3: 3, 4: 2})
        shared_rows = [e for e in self.eps if pep_counts[e["pep"]] > 1]
        self.assertEqual(len(shared_rows), 25)
        self.assertEqual(len({e["id"] for e in shared_rows}), 25)

    def test_134_unestimated_frequencies(self):
        unest = [e for e in self.eps if e["hprc_pct"] is None]
        self.assertEqual(len(unest), 134)
        for e in unest:
            self.assertIsNone(e["hprc_anc"])
            self.assertTrue(e["pop_note"].startswith("Not estimated"), e["pop_note"])
        # Confirm none of the legacy fabricated pop_notes remain with 100.0
        for e in self.eps:
            self.assertNotIn(e["pop_note"], ("GRCh38 predicted ORF", "GENCODE Ribo-seq catalog"))

    def test_evidence_reclassification_and_wording(self):
        by_key = {(e["gene"], e["pep"]): e for e in self.eps}
        # 4 exact peptide-named MS observations
        for k in (
            ("ERVH-3", "SRLPSLFLL"),
            ("LINC00520", "VFLKFSRRF"),
            ("LINC00520", "LSRLPSIAF"),
            ("LINC02099", "AETSPADSL"),
        ):
            self.assertEqual(by_key[k]["evidence"], "Peptide detected", k)
            self.assertIn("Reported in the cited material", by_key[k]["ev_peptide"])
        # 2 protein-level parent MS observations
        for k in (("LINC00973", "VWVMKPQRF"), ("LINC00973", "FLEEEVWVM")):
            self.assertEqual(by_key[k]["evidence"], "Protein detected", k)
            self.assertTrue(by_key[k].get("parent_ms_note"))
            self.assertEqual(by_key[k]["ms"], "")
        # 5 parent-only MS rows downgraded to Ribosome profiling
        for k in (
            ("ERVH-3", "WSHPPAATL"),
            ("ERVH-3", "SPATLYPSL"),
            ("ERVH-3", "YSRSPATLY"),
            ("LINC00520", "FLLPIKPVL"),
            ("LINC00520", "KLDWAQEYV"),
        ):
            self.assertEqual(by_key[k]["evidence"], "Ribosome profiling", k)
            self.assertTrue(by_key[k].get("parent_ms_note"))
            self.assertEqual(by_key[k]["ms"], "")
        # Exact tier counts
        tiers = dict(sorted(Counter(e["evidence"] for e in self.eps).items()))
        self.assertEqual(
            tiers,
            {
                "ORF predicted": 33,
                "Peptide detected": 4,
                "Polysome association": 10,
                "Protein detected": 2,
                "RNA detected": 164,
                "Ribosome profiling": 145,
            },
        )
        # Never say "Not directly detected" (sounds like experimental negative)
        for e in self.eps:
            for field in ("ev_peptide", "ev_protein", "ev_orf", "ev_rna"):
                self.assertNotIn("Not directly detected", e.get(field) or "")
        # 31 records with neither GTEx nor TCGA must NOT be labeled "RNA detected"
        neither_rows = [e for e in self.eps if e["expr_status"] == "neither"]
        self.assertEqual(len(neither_rows), 31)
        for e in neither_rows:
            self.assertNotEqual(e["evidence"], "RNA detected", e["id"])
            self.assertNotIn("RNA detected", e["ev_rna"], e["id"])
            self.assertIn("Unknown", e["ev_rna"], e["id"])

    def test_prosit_mirrors_attribution(self):
        self.assertEqual(len(self.mirrors), 6)
        self.assertEqual(len({m["pep"] for m in self.mirrors}), 5)
        peps = {e["pep"] for e in self.eps}
        self.assertEqual(len({m["pep"] for m in self.mirrors if m["pep"] in peps}), 3)
        by_id = {m["id"]: m for m in self.mirrors}
        self.assertEqual(by_id["OD5P_47981_LRLAEALAF"]["role"], "RUNNERUP")
        for e in self.eps:
            for mid in e.get("mirror_ids") or []:
                self.assertEqual(by_id[mid]["pep"], e["pep"])
        # SRLPSLFLL has both z=2+ and z=1+
        srl = next(e for e in self.eps if e["gene"] == "ERVH-3" and e["pep"] == "SRLPSLFLL")
        self.assertEqual(len(srl["mirror_ids"]), 2)

    def test_expression_profiles_and_shared_ids(self):
        self.assertEqual(len({e["gene"] for e in self.eps}), 87)
        profs = self.expr["profiles"]
        self.assertEqual(len(profs), 85)
        both = sum(1 for v in profs.values() if v.get("gtex") and v.get("tcga"))
        norm_only = sum(1 for v in profs.values() if v.get("gtex") and not v.get("tcga"))
        tum_only = sum(1 for v in profs.values() if not v.get("gtex") and v.get("tcga"))
        neither = sum(1 for v in profs.values() if not v.get("gtex") and not v.get("tcga"))
        self.assertEqual((both, norm_only, tum_only, neither), (75, 4, 0, 6))
        ervh3 = next(e for e in self.eps if e["gene"] == "ERVH-3")
        self.assertEqual(ervh3["expr_relation"]["kind"], "same_locus_alias")
        ervmer = next(e for e in self.eps if e["gene"] == "ERVMER61-1")
        self.assertEqual(ervmer["expr_relation"]["kind"], "shared_host_gene")
        self.assertIsNone(ervmer["pandark_uid"])
        self.assertGreater(len(ervmer["pandark_candidates"]), 0)

    def test_hla_carrier_metadata(self):
        self.assertEqual(self.hla["metadata"]["frequency_type"], "unresolved_unverified_beyond_code_comment")

    def test_manifest_sha256_and_counts(self):
        self.assertEqual(self.manifest["build_date"], "2026-12-17")
        self.assertEqual(len(self.targets), 12)
        self.assertEqual(self.manifest["counts"]["local_api_targets_subset"], 12)
        for fname, info in self.manifest["files"].items():
            fp = os.path.join(DATA, fname)
            self.assertTrue(os.path.isfile(fp), fname)
            self.assertEqual(sha256_file(fp), info["sha256"], fname)
            self.assertEqual(os.path.getsize(fp), info["bytes"], fname)

    def test_frontend_syntax_and_no_legacy_claims(self):
        app_js = os.path.join(DOCS, "js", "app.js")
        res = subprocess.run(["node", "--check", app_js], capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        with open(app_js, encoding="utf-8") as fh:
            js_txt = fh.read()
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh:
            html_txt = fh.read()
        with open(os.path.join(ROOT, "CITATION.cff"), encoding="utf-8") as fh:
            cff_txt = fh.read()
        with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as fh:
            readme_txt = fh.read()
        self.assertNotIn("?? 100", js_txt)
        self.assertNotIn("epitopesByPep[", js_txt)
        self.assertNotIn("bi('check-circle-fill'", js_txt)
        self.assertNotIn("safety-audited", readme_txt.lower())
        self.assertNotIn("Safety Screener", html_txt)
        self.assertNotIn("version: 1.0.0", cff_txt)
        self.assertIn('version: "2026-12-17"', cff_txt)
        self.assertIn("date-released: 2026-12-17", cff_txt)
        # Consistent record-unit counts (358 records; 358 peptide-source pairs / 342 distinct sequences)
        self.assertNotIn("358 epitopes", html_txt)
        self.assertNotIn("358 curated epitopes", html_txt)
        self.assertNotIn("candidate epitopes (241)", html_txt)
        self.assertNotIn("transposon epitopes (106)", html_txt)
        self.assertIn("Catalog totals (358 records)", html_txt)
        self.assertIn("358 peptide&ndash;source pairs (342 distinct sequences)", html_txt)
        self.assertIn("All 358 peptide&ndash;source pairs (342 distinct sequences)", html_txt)
        self.assertNotRegex(js_txt, r"\$\{[^}]+\}\s+epitopes\b")
        self.assertNotIn("Selected panel epitopes", js_txt)
        self.assertNotIn("Export epitopes (", js_txt)
        self.assertIn("Catalog totals (${APP.epitopes.length} records)", js_txt)
        self.assertIn("${filtered.length} of ${APP.epitopes.length} records", js_txt)
        self.assertIn("${list.length} of ${APP.epitopes.length} records", js_txt)
        self.assertIn("(${filteredEpitopes.length} record${filteredEpitopes.length === 1 ? '' : 's'})", js_txt)
        self.assertIn("Selected panel records (${eps.length})", js_txt)
        self.assertIn("My Selected Panel (${selectedPanel.size} record${selectedPanel.size === 1 ? '' : 's'})", js_txt)
        # Stable URLs and export filenames preserved
        self.assertIn('data-view="epitopes"', html_txt)
        self.assertIn("data/epitopes.json", js_txt)
        self.assertIn("DarkEpi_${filteredEpitopes.length}_epitopes", js_txt)
        self.assertIn("DarkEpi_${outSlug}_${arr.length}_epitopes", js_txt)

    def test_local_api_health_and_endpoints(self):
        sys.path.insert(0, os.path.join(ROOT, "server"))
        import app as de_api
        de_api.load_indices()
        srv = ThreadingHTTPServer(("127.0.0.1", 0), de_api.DarkEpiHandler)
        port = srv.server_address[1]
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        try:
            with urlopen(f"http://127.0.0.1:{port}/api/health") as resp:
                health = json.loads(resp.read())
            self.assertEqual(health["status"], "ok", health)
            self.assertTrue(health["manifest_verified"])
            self.assertEqual(health["n_epitopes"], 358)
            self.assertEqual(health["n_targets_subset"], 12)
            with urlopen(f"http://127.0.0.1:{port}/api/epitopes") as resp:
                eps = json.loads(resp.read())
            self.assertEqual(len(eps), 358)
            with urlopen(f"http://127.0.0.1:{port}/api/targets") as resp:
                tgts = json.loads(resp.read())
            self.assertEqual(len(tgts), 12)
        finally:
            srv.shutdown()
            srv.server_close()


if __name__ == "__main__":
    unittest.main()
