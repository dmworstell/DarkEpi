#!/usr/bin/env python3
"""
DarkEpi REST API Server (optional standalone Python server for programmatic access).
Provides real-time I=L Swiss-Prot TCR off-target screening, HPA single-cell expression lookup,
and static JSON endpoints for the 358-row catalog, 12-parent target subset, CCLE lines, Prosit mirrors,
and dated manifest.
Run locally: python3 server/app.py --port 8020
"""
import argparse
import gzip
import hashlib
import json
import os
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "docs", "data"))
PROTEINS = []
HPA = {}


def load_indices():
    global PROTEINS, HPA
    t0 = time.time()
    with gzip.open(os.path.join(DATA_DIR, "sprot_human.min.gz"), "rt") as f:
        for l in f:
            l = l.strip()
            if not l or "\t" not in l:
                continue
            meta, raw = l.split("\t", 1)
            parts = meta.split("|")
            PROTEINS.append((parts[0], parts[1] if len(parts) > 1 else parts[0], raw, raw.replace("I", "L")))
    with gzip.open(os.path.join(DATA_DIR, "hpa_vital_lookup.json.gz"), "rt") as f:
        HPA = json.load(f)
    print(f"Loaded {len(PROTEINS):,} Swiss-Prot proteins + {len(HPA):,} HPA genes in {time.time()-t0:.2f}s")


def screen_peptides(peptides):
    t0 = time.time()
    uniq = list(dict.fromkeys(p.strip().upper() for p in peptides if 8 <= len(p.strip()) <= 14))
    qil = [p.replace("I", "L") for p in uniq]
    seed3 = {}
    for qi, s in enumerate(qil):
        if len(s) >= 9:
            for off in (0, 3, 6):
                seed3.setdefault(s[off:off+3], []).append((qi, off))
    best_d = [99] * len(uniq)
    best_hits = [[] for _ in uniq]
    for acc, gene, raw, sil in PROTEINS:
        n = len(sil)
        if n < 9:
            continue
        for i in range(n - 2):
            hits = seed3.get(sil[i:i+3])
            if not hits:
                continue
            for qi, off in hits:
                st = i - off
                ql = qil[qi]
                L = len(ql)
                if st < 0 or st + L > n:
                    continue
                max_allow = best_d[qi] if best_d[qi] < 2 else 2
                d = 0
                for j in range(L):
                    if sil[st+j] != ql[j]:
                        d += 1
                        if d > max_allow:
                            break
                if d <= max_allow:
                    mraw = raw[st:st+L]
                    if d < best_d[qi]:
                        best_d[qi] = d
                        best_hits[qi] = [{"acc": acc, "gene": gene, "pep": mraw, "pos": st + 1, "hpa": HPA.get(gene)}]
                    elif d == best_d[qi] and len(best_hits[qi]) < 4:
                        if not any(x["gene"] == gene and x["pep"] == mraw for x in best_hits[qi]):
                            best_hits[qi].append({"acc": acc, "gene": gene, "pep": mraw, "pos": st + 1, "hpa": HPA.get(gene)})
    out = []
    for qi, pep in enumerate(uniq):
        d = best_d[qi]
        out.append({
            "pep": pep, "d_il": 3 if d >= 99 else d, "d_label": ">=3" if d >= 99 else str(d),
            "status": "EXACT_SELF" if d == 0 else ("CLOSE_MATCH_D1" if d == 1 else "NO_PROTEOME_FLAG"),
            "screen_label": "Exact human match" if d == 0 else ("Close match (1 aa)" if d == 1 else "No proteome flag"),
            "hits": best_hits[qi],
        })
    return {"elapsed_ms": round((time.time() - t0) * 1000, 1), "results": out}


class DarkEpiHandler(BaseHTTPRequestHandler):
    def _send(self, obj, code=200):
        body = json.dumps(obj).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_OPTIONS(self):
        self.send_response(204)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.end_headers()

    def do_GET(self):
        p = urlparse(self.path).path
        if p in ("/", "/api/health"):
            mpath = os.path.join(DATA_DIR, "manifest.json")
            if os.path.exists(mpath):
                with open(mpath, "r", encoding="utf-8") as fh:
                    manifest = json.load(fh)
            else:
                manifest = {}
            with open(os.path.join(DATA_DIR, "epitopes.json"), "r", encoding="utf-8") as fh:
                ep_count = len(json.load(fh))
            with open(os.path.join(DATA_DIR, "targets.json"), "r", encoding="utf-8") as fh:
                tgt_count = len(json.load(fh))
            exp_ep = manifest.get("counts", {}).get("epitope_source_pairs")
            exp_tgt = manifest.get("counts", {}).get("local_api_targets_subset")
            sha_ok = True
            mismatches = []
            for fname, finfo in manifest.get("files", {}).items():
                fp = os.path.join(DATA_DIR, fname)
                if not os.path.exists(fp):
                    sha_ok = False
                    mismatches.append(f"missing:{fname}")
                    continue
                h = hashlib.sha256()
                with open(fp, "rb") as fh:
                    for ch in iter(lambda: fh.read(1 << 20), b""):
                        h.update(ch)
                if h.hexdigest() != finfo.get("sha256"):
                    sha_ok = False
                    mismatches.append(f"sha256:{fname}")
            if exp_ep is not None and ep_count != exp_ep:
                sha_ok = False
                mismatches.append(f"epitopes:{ep_count}!={exp_ep}")
            if exp_tgt is not None and tgt_count != exp_tgt:
                sha_ok = False
                mismatches.append(f"targets:{tgt_count}!={exp_tgt}")
            return self._send({
                "status": "ok" if sha_ok else "mismatch",
                "service": "DarkEpi API",
                "build_date": manifest.get("build_date"),
                "release_id": manifest.get("release_id"),
                "release_short_id": manifest.get("release_short_id"),
                "n_epitopes": ep_count,
                "n_targets_subset": tgt_count,
                "targets_subset_note": "/api/targets returns the 12 curated parent records; use /api/epitopes for all 358 browser peptide-source rows.",
                "n_sprot": len(PROTEINS),
                "n_hpa": len(HPA),
                "manifest_verified": sha_ok,
                "mismatches": mismatches,
            })
        if p == "/api/manifest":
            with open(os.path.join(DATA_DIR, "manifest.json"), "r", encoding="utf-8") as fh:
                return self._send(json.load(fh))
        if p == "/api/epitopes":
            with open(os.path.join(DATA_DIR, "epitopes.json"), "r", encoding="utf-8") as fh:
                return self._send(json.load(fh))
        if p == "/api/targets":
            with open(os.path.join(DATA_DIR, "targets.json"), "r", encoding="utf-8") as fh:
                return self._send(json.load(fh))
        if p == "/api/ccle":
            with open(os.path.join(DATA_DIR, "ccle_models.json"), "r", encoding="utf-8") as fh:
                return self._send(json.load(fh))
        if p == "/api/mirrors":
            with open(os.path.join(DATA_DIR, "prosit_mirrors.json"), "r", encoding="utf-8") as fh:
                return self._send(json.load(fh))
        return self._send({
            "error": "Not found",
            "endpoints": ["/api/health", "/api/manifest", "/api/epitopes", "/api/targets (12-parent subset)", "/api/ccle", "/api/mirrors", "/api/screen (POST)"],
        }, 404)

    def do_POST(self):
        if urlparse(self.path).path == "/api/screen":
            n = int(self.headers.get("Content-Length", "0"))
            payload = json.loads(self.rfile.read(n).decode("utf-8"))
            peps = payload.get("peptides", [])
            return self._send(screen_peptides(peps))
        return self._send({"error": "Not found"}, 404)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8020)
    args = ap.parse_args()
    load_indices()
    srv = ThreadingHTTPServer((args.host, args.port), DarkEpiHandler)
    print(f"DarkEpi API listening on http://{args.host}:{args.port}")
    srv.serve_forever()
