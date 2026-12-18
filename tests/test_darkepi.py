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
                "ORF predicted": 32,
                "Peptide detected": 4,
                "Polysome association": 10,
                "Protein detected": 2,
                "RNA detected": 165,
                "Ribosome profiling": 145,
            },
        )
        # Never say "Not directly detected" (sounds like experimental negative)
        for e in self.eps:
            for field in ("ev_peptide", "ev_protein", "ev_orf", "ev_rna"):
                self.assertNotIn("Not directly detected", e.get(field) or "")
        # 30 records with neither GTEx nor TCGA must NOT be labeled "RNA detected"
        neither_rows = [e for e in self.eps if e["expr_status"] == "neither"]
        self.assertEqual(len(neither_rows), 30)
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
        self.assertEqual((both, norm_only, tum_only, neither), (77, 3, 0, 5))
        ervh3 = next(e for e in self.eps if e["gene"] == "ERVH-3")
        self.assertEqual(ervh3["expr_relation"]["kind"], "same_locus_alias")
        ervmer = next(e for e in self.eps if e["gene"] == "ERVMER61-1")
        self.assertEqual(ervmer["expr_relation"]["kind"], "shared_host_gene")
        self.assertIsNone(ervmer["pandark_uid"])
        self.assertGreater(len(ervmer["pandark_candidates"]), 0)

    def test_hla_carrier_metadata(self):
        meta = self.hla["metadata"]
        self.assertEqual(meta["frequency_type"], "carrier_frequency")
        self.assertTrue(meta["allele_frequency_also_provided"])
        self.assertEqual(len(self.hla["alleles"]), 21)
        self.assertEqual(set(self.hla["alleles"].keys()), set(self.hla["allele_freqs"].keys()))
        self.assertIn("10.1371/journal.pone.0206512", meta["source"])
        for a, d in self.hla["alleles"].items():
            for reg in ("Global", "AFR", "AMR", "EAS", "EUR", "SAS"):
                cf = d[reg]
                af = self.hla["allele_freqs"][a][reg]
                self.assertGreaterEqual(cf, af, f"{a} {reg}: carrier {cf} < allele {af}")
        # Verify bundled primary source checksums exist
        for info in meta["primary_files"].values():
            fp = os.path.join(ROOT, info["path"])
            self.assertTrue(os.path.isfile(fp), fp)
            self.assertEqual(sha256_file(fp), info["sha256"], fp)

    def test_manifest_sha256_and_counts(self):
        self.assertEqual(self.manifest["build_date"], "2026-12-18")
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
        self.assertIn('version: "2026-12-18"', cff_txt)
        self.assertIn("date-released: 2026-12-18", cff_txt)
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
            self.assertEqual(health["release_id"], self.manifest["release_id"])
            with urlopen(f"http://127.0.0.1:{port}/api/epitopes") as resp:
                eps = json.loads(resp.read())
            self.assertEqual(len(eps), 358)
            with urlopen(f"http://127.0.0.1:{port}/api/targets") as resp:
                tgts = json.loads(resp.read())
            self.assertEqual(len(tgts), 12)
        finally:
            srv.shutdown()
            srv.server_close()


    def test_audit2_pop_notes_and_herv_k113(self):
        req = ("AFR", "AMR", "EAS", "EUR", "SAS")
        overall_no_anc = 0
        for e in self.eps:
            pn = e.get("pop_note") or ""
            self.assertNotEqual(pn, "All ancestries (99%)", e["id"])
            if pn == "All ancestries (100%)":
                self.assertEqual(e.get("hprc_pct"), 100, e["id"])
                anc = e.get("hprc_anc") or {}
                for g in req:
                    self.assertEqual(float(anc.get(g)), 100.0, f"{e['id']} {g}")
            if e.get("hprc_pct") is not None:
                anc = e.get("hprc_anc") or {}
                if not all(anc.get(g) is not None for g in req):
                    overall_no_anc += 1
        self.assertEqual(overall_no_anc, 0, "Every estimated record must carry 5-superpopulation counts")
        self.assertEqual(self.manifest["counts"]["population_freq_overall_without_ancestry"], 0)
        k113 = [e for e in self.eps if e["gene"] == "HERV-K113"]
        self.assertEqual(len(k113), 14)
        for e in k113:
            self.assertIsNotNone(e["hprc_anc"])
            self.assertNotIn("pop_prose_unverified", e)
            if "Env" in e["orf"]:
                self.assertAlmostEqual(e["hprc_pct"], 13.36, places=2)
                self.assertAlmostEqual(e["hprc_anc"]["SAS"], 13.64, places=2)
            else:
                self.assertAlmostEqual(e["hprc_pct"], 13.53, places=2)
                self.assertAlmostEqual(e["hprc_anc"]["SAS"], 14.77, places=2)
            self.assertAlmostEqual(e["hprc_anc"]["AFR"], 21.28, places=2)
            self.assertAlmostEqual(e["hprc_anc"]["EUR"], 6.58, places=2)
        erv3 = [e for e in self.eps if e["gene"] == "ERV3-1"]
        for e in erv3:
            self.assertAlmostEqual(e["hprc_pct"], 88.31, places=2)
            self.assertNotIn("pop_prose_unverified", e)
        k18 = [e for e in self.eps if e["gene"] == "ERVK-18"]
        for e in k18:
            self.assertAlmostEqual(e["hprc_pct"], 45.89, places=2)
        aet = next(e for e in self.eps if e["id"] == "AETSPADSL__LINC02099")
        self.assertNotEqual(aet["pop_note"], "All ancestries (100%)")
        self.assertIn("99.3%", aet["pop_note"])

    def test_audit2_pandark_links_verified_and_release_id(self):
        pan_data = os.path.abspath(os.path.join(ROOT, "..", "PanDarkDB", "docs", "data"))
        if os.path.isdir(pan_data):
            with open(os.path.join(pan_data, "hml2_322.json"), encoding="utf-8") as fh:
                hml2 = json.load(fh)
            with gzip.open(os.path.join(pan_data, "te_loci.json.gz"), "rt", encoding="utf-8") as fh:
                te_loci = json.load(fh)
            with gzip.open(os.path.join(pan_data, "ncorfs.json.gz"), "rt", encoding="utf-8") as fh:
                ncorfs = json.load(fh)
            with gzip.open(os.path.join(pan_data, "lncrna_te_exons.json.gz"), "rt", encoding="utf-8") as fh:
                lnc = json.load(fh)
            with gzip.open(os.path.join(pan_data, "pseudogenes_te.json.gz"), "rt", encoding="utf-8") as fh:
                pg = json.load(fh)
            with gzip.open(os.path.join(pan_data, "noncoding_1992.json.gz"), "rt", encoding="utf-8") as fh:
                ncg = json.load(fh)
            hml2_ids = {x["id"] for x in hml2}
            live = {f"hml2:{x['id']}" for x in hml2}
            live |= {f"loc:{x['id']}" for x in te_loci if x["id"] not in hml2_ids}
            live |= {f"orf:{x['id']}" for x in ncorfs}
            seen_ep = {x["ensg"].split(".")[0].upper() for x in lnc} | {x["ensg"].split(".")[0].upper() for x in pg}
            live |= {f"lnc:{x['ensg']}" for x in lnc} | {f"pg:{x['ensg']}" for x in pg}
            live |= {f"ncg:{x['ensg']}" for x in ncg if x["ensg"].split(".")[0].upper() not in seen_ep}
            for e in self.eps:
                if e.get("pandark_uid"):
                    self.assertIn(e["pandark_uid"], live, e["id"])
                for c in e.get("pandark_candidates") or []:
                    self.assertIn(c["uid"], live, f"{e['id']} -> {c['uid']}")
        ervm = [e for e in self.eps if e["gene"] == "ERVMER61-1"]
        self.assertEqual(len(ervm), 3)
        for e in ervm:
            cuids = [c["uid"] for c in e["pandark_candidates"]]
            self.assertEqual(len(cuids), 3)
            self.assertNotIn("ncg:ENSG00000230426", cuids)
            self.assertIn("lnc:ENSG00000230426", cuids)
        # All 4 previously unlinked single-locus HERVs now resolve to direct PanDarkDB UIDs
        expected_direct = {
            "ERVK-19": "hml2:CURATED_ERVK-28",
            "ERVFC1-1": "loc:HERVFC1_7q36.2",
            "ERVS71-1": "loc:HERVS71_19p12a",
            "ERVPABLB-1": "loc:PABLB_3p24.3",
        }
        for sym, want_uid in expected_direct.items():
            sub = [e for e in self.eps if e["gene"] == sym]
            self.assertEqual(len(sub), 5, sym)
            for e in sub:
                self.assertEqual(e["pandark_uid"], want_uid, e["id"])
                self.assertEqual(e.get("pandark_scope"), "single_locus", e["id"])
        for sym in ("ERVS71-1", "ERVPABLB-1"):
            for e in self.eps:
                if e["gene"] == sym:
                    self.assertEqual(e["strand"], "+", e["id"])
        l1 = [e for e in self.eps if e["gene"] == "LINE-1 (L1HS)"]
        self.assertEqual(len(l1), 5)
        for e in l1:
            self.assertIsNone(e["pandark_uid"])
            self.assertEqual(e.get("pandark_scope"), "multi_locus_family")
            self.assertEqual(e.get("pandark_search_query"), "L1HS")
        self.assertEqual(self.manifest["counts"]["pandark_direct_links"], 350)
        self.assertEqual(self.manifest["counts"]["pandark_candidate_lists"], 3)
        self.assertEqual(self.manifest["counts"]["pandark_multi_locus_family"], 5)
        self.assertEqual(self.manifest["counts"]["pandark_unmapped"], 0)

        rid = self.manifest["release_id"]
        sid = self.manifest["release_short_id"]
        self.assertEqual(rid, f"2026-12-18-{sid}")
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            js_txt = fh.read()
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh:
            html_txt = fh.read()
        self.assertIn(f"const DE_RELEASE_ID = '{rid}';", js_txt)
        self.assertIn(f"css/style.css?r={sid}", html_txt)
        self.assertIn(f"js/app.js?r={sid}", html_txt)
        self.assertIn("<h2>Source and HLA frequencies</h2>", html_txt)
        self.assertIn("observed 2-field carrier frequencies", html_txt)
        self.assertIn("Abi-Rached et al., PLOS ONE 2018", html_txt)
        self.assertNotIn("We have not verified whether the HLA values count people or alleles.", html_txt)
        self.assertNotIn("unresolved beyond code comment", html_txt)
        self.assertNotIn("unresolved_unverified_beyond_code_comment", js_txt)
        self.assertNotIn("Combined headline withheld", html_txt)
        self.assertNotIn("Combined headline withheld</div>", js_txt)
        su_s = js_txt.index("function syncUrlState(")
        su_e = js_txt.index("\nasync function copyCurrentViewLink(", su_s)
        self.assertNotIn("activeCellHlaFilter", js_txt[su_s:su_e])

    def test_audit2_order_invariance_and_within_orf_disagreements(self):
        app_js = os.path.join(DOCS, "js", "app.js")
        node_code = r"""
const fs = require('fs'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
const eps = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const hla = JSON.parse(fs.readFileSync(process.argv[3], 'utf8'));
function sliceFn(a, b) {
  const s = src.indexOf(a), e = src.indexOf(b, s);
  if (s < 0 || e < 0) throw new Error('missing ' + a);
  return src.slice(s, e);
}
const code = `
const DE_BUILD_DATE = '2026-12-17';
const DE_RELEASE_ID = '2026-12-17-test';
const DE_MANIFEST_URL = 'https://dmworstell.github.io/DarkEpi/data/manifest.json';
const REQ_ANC_GROUPS = ['AFR','AMR','EAS','EUR','SAS'];
const EV_ORDER = {'Peptide detected':0,'Protein detected':1,'Ribosome profiling':2,'Polysome association':3,'RNA detected':4,'ORF predicted':5};
const esc = s => String(s??'');
` + sliceFn('function stableAncKey(', '\nconst TCGA_FULL_NAMES =')
  + '\n' + sliceFn('function buildSourceOrfRows(', '\nfunction renderTargetsTable(')
  + '\n' + sliceFn('function buildSourceOrfExport(', '\nfunction exportEpitopesBed6(')
  + '\nconst APP = { epitopes: [], hlaFreqs: null }; const selectedPanel = new Map();'
  + '\nconst CSS = { escape: s => s };'
  + '\nlet DYNAMIC_PRESETS = {};'
  + '\nconst dummySel = { value: "", innerHTML: "", querySelector: () => null };'
  + '\nconst document = { getElementById: id => id === "cov-preset" ? dummySel : null };'
  + '\n' + sliceFn('function populateCoveragePresets(', '\nfunction applyCovPreset(')
  + `
eps.forEach(e => { e._hlas = String(e.hla_all || e.hla || '').split(/[,;\\s]+/).filter(x => x.startsWith('HLA-')); e._maxPct = -1; });
function seededShuffle(arr, seed) {
  const a = [...arr];
  let s = seed;
  for (let i = a.length - 1; i > 0; i--) {
    s = (s * 1664525 + 1013904223) >>> 0;
    const j = s % (i + 1);
    [a[i], a[j]] = [a[j], a[i]];
  }
  return a;
}
function run(list) {
  APP.epitopes = list; APP.hlaFreqs = hla; dummySel.value = '';
  populateCoveragePresets();
  return {
    tExp: buildTargetExport(list),
    oExp: buildSourceOrfExport(list),
    presets: Object.keys(DYNAMIC_PRESETS).sort().map(k => [k, DYNAMIC_PRESETS[k]]),
  };
}
const base = run(eps);
const rev = run([...eps].reverse());
const shufs = [1,2,3,4,5].map(s => run(seededShuffle(eps, s)));
const sameRev = JSON.stringify(base) === JSON.stringify(rev);
const sameShuf = shufs.every(x => JSON.stringify(base) === JSON.stringify(x));
const th = base.tExp.hdr;
const tMap = Object.fromEntries(base.tExp.rows.map(r => { const o = Object.fromEntries(th.map((k,i)=>[k,r[i]])); return [o.target_gene, o]; }));
const oh = base.oExp.hdr;
const oMap = Object.fromEntries(base.oExp.rows.map(r => { const o = Object.fromEntries(oh.map((k,i)=>[k,r[i]])); return [o.source_orf_id, o]; }));
const pMap = Object.fromEntries(base.presets);
console.log(JSON.stringify({
  sameRev, sameShuf,
  nTargets: base.tExp.rows.length,
  nOrfs: base.oExp.rows.length,
  rp1: tMap['RP1-155D22.2'],
  rp1Presets: Object.keys(pMap).filter(k => k.includes('RP1-155D22.2')).sort(),
  mir: tMap['MIR4280HG'],
  linc: tMap['LINC00589'],
  ensg: tMap['ENSG00000266928'],
  mirPresets: Object.keys(pMap).filter(k => k.includes('MIR4280HG')).sort(),
  lincOrf: oMap['LINC00589__ENST00000770778__134_aa_polysome_ORF'],
  lincPresets: Object.keys(pMap).filter(k => k.includes('LINC00589')).sort(),
  ensgPreset: pMap['orf:ENSG00000266928__ENST00000837855__95_aa_polysome_ORF'],
  k113Presets: Object.keys(pMap).filter(k => k.includes('HERV-K113')).sort().map(k => [k, pMap[k]]),
}));
`;
vm.runInNewContext(code, { eps, hla, console, JSON, Number, String, Boolean, Math, Array, Object, Set, Map });
"""
        ev = subprocess.run(
            ["node", "-e", node_code, app_js, os.path.join(DATA, "epitopes.json"), os.path.join(DATA, "hla_pop_freqs.json")],
            capture_output=True, text=True, check=True,
        )
        out = json.loads(ev.stdout)
        self.assertTrue(out["sameRev"], "Reversed input changed DarkEpi output!")
        self.assertTrue(out["sameShuf"], "Shuffled input changed DarkEpi output!")
        self.assertEqual(out["nTargets"], 87)
        self.assertEqual(out["nOrfs"], 159)
        self.assertEqual(out["rp1"]["source_locus_freq_pct"], "Multiple ORFs")
        self.assertIn("13.2%", out["rp1"]["source_orf_breakdown"])
        self.assertIn("86.8%", out["rp1"]["source_orf_breakdown"])
        self.assertEqual(len(out["rp1Presets"]), 2)
        self.assertEqual(out["mir"]["source_locus_freq_pct"], "Multiple ORFs")
        self.assertEqual(len(out["mirPresets"]), 2)
        self.assertEqual(out["ensg"]["source_locus_freq_pct"], "Differs across records")
        self.assertEqual(out["linc"]["source_locus_freq_pct"], "Multiple ORFs")
        self.assertEqual(out["lincOrf"]["source_locus_freq_pct"], "Differs across records")
        self.assertIn("99.3%", out["lincOrf"]["record_freq_breakdown"])
        self.assertIn("99.6%", out["lincOrf"]["record_freq_breakdown"])
        self.assertEqual(len(out["lincPresets"]), 2)
        self.assertTrue(out["ensgPreset"]["freqDiffers"])
        self.assertIsNone(out["ensgPreset"]["hprcPct"])
        for k in ("afr", "amr", "eas", "eur", "sas"):
            self.assertEqual(out["ensgPreset"][k], "")
        self.assertEqual(len(out["k113Presets"]), 3)
        k113_map = dict(out["k113Presets"])
        k113_env = next(v for k, v in k113_map.items() if "699_aa_Env" in k)
        self.assertAlmostEqual(k113_env["hprcPct"], 13.36, places=2)
        self.assertEqual(k113_env["afr"], "21.3")
        self.assertEqual(k113_env["eur"], "6.6")


if __name__ == "__main__":
    unittest.main()
