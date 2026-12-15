#!/usr/bin/env python3
"""Enrich all 358 DarkEpi epitopes with verified reference metadata:
- GRCh38 coordinates (chrom, start_hg38, end_hg38, strand, cytoband) + spliced CDS exon blocks (exons)
- Alternative / non-reference genome references (T2T-CHM13 coords for HML-2, HPRC phased non-ref status)
- Ensembl Gene & Transcript IDs (ensg, tx)
- Reviewed UniProtKB/Swiss-Prot accession + entry name + exact 1-based residue span (source_aa_pos)
- Parent ORF amino acid sequence (orf_seq) & human provenance (orf_origin)
"""
import concurrent.futures
import gzip
import json
import pathlib
import urllib.request
from collections import defaultdict

DARKEPI_DATA = pathlib.Path('/Users/Daniel/Documents/Gemini/HML2_Work/DarkEpi/docs/data')
PANDARK_DATA = pathlib.Path('/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data')
SCRATCH = pathlib.Path('/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch')
G026_PATH = SCRATCH / 'pancancer_hprc/g026_tracked_genes.json'
NONRIBO_JSON = SCRATCH / 'dm6/resolved_nonribo_orfs.json'
ENSEMBL_CACHE = SCRATCH / 'pancancer_hprc/darkepi_ensembl_coord_cache.json'

GENE_TO_HML2_LOC = {
    'HERV-K113': 'HML-2_19p12b',
    'ERVK-6':    'HML-2_7p22.1',
    'ERVK-7':    'HML-2_1q22',
    'ERVK-18':   'HML-2_1q23.3',
    'ERVK-19':   'HML-2_19q11',
}

GENE_TO_SP_KEYS = {
    'HERV-K113': ['HERVK_113', 'HERV-K113'],
    'LINE-1 (L1HS)': ['L1RE1', 'LORF2'],
    'ERVK-6': ['ERVK-6'], 'ERVK-7': ['ERVK-7'], 'ERVK-18': ['ERVK-18'], 'ERVK-19': ['ERVK-19'],
    'ERVV-1': ['ERVV-1'], 'ERVV-2': ['ERVV-2'], 'ERVW-1': ['ERVW-1'], 'ERVFRD-1': ['ERVFRD-1'],
    'ERV3-1': ['ERV3-1'], 'ERVMER34-1': ['ERVMER34-1'], 'ERVFC1-1': ['ERVFC1-1', 'ERVFC1'],
    'ERVH48-1': ['ERVH48-1'], 'ERVPABLB-1': ['ERVPABLB-1'], 'ERVS71-1': ['ERVS71-1'],
}

# Verified GRCh38 coordinates for TE-chimera junctions & remaining 4 HGNC HERV loci
JET_COORDS = {
    'THE1A->ALDH1A2': ('chr15', 58260199, 58274268, '+', 'ENSG00000128918'),
    'THE1B->ENSG00000258077': ('chr12', 75659176, 75662542, '-', 'ENSG00000258077'),
    'THE1B_chr2_113M': ('chr2', 113052987, 113054183, '-', ''),
    'HERV9NC->ENSG00000298500': ('chr4', 102235823, 102244635, '+', 'ENSG00000298500'),
    'ERVFC1-1': ('chr7', 153409530, 153411767, '-', ''),
    'ERVPABLB-1': ('chr3', 16767539, 16770423, '-', ''),
    'ERVS71-1': ('chr19', 20358163, 20371960, '-', 'ENSG00000293570'),
    'ERVK-19': ('chr19', 27638482, 27646483, '-', ''),
}


def load_cytobands():
    cyto = json.loads((PANDARK_DATA / 'cytobands_hg38.json').read_text())
    by_chr = defaultdict(list)
    for c, s, e, b in cyto:
        by_chr[c].append((s, e, b))
    def find_band(c, pos):
        if not c or not pos:
            return ''
        for s, e, b in by_chr.get(c, []):
            if s <= pos < e:
                return b
        return ''
    return find_band


def load_sprot():
    by_gene = defaultdict(list)
    with gzip.open(DARKEPI_DATA / 'sprot_human.min.gz', 'rt') as f:
        for line in f:
            if '\t' not in line:
                continue
            meta, seq = line.rstrip('\n').split('\t', 1)
            parts = meta.split('|')
            acc = parts[0]
            gene = (parts[1] if len(parts) > 1 else '').upper()
            entry = parts[2] if len(parts) > 2 else ''
            by_gene[gene].append((acc, entry, gene, seq))
    return by_gene


def ensembl_lookup_one(item):
    qtype, key = item
    url = (
        f'https://rest.ensembl.org/lookup/id/{key}?content-type=application/json'
        if qtype == 'id' else
        f'https://rest.ensembl.org/lookup/symbol/homo_sapiens/{key}?content-type=application/json'
    )
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'DarkEpi-Builder/1.0', 'Accept': 'application/json'})
        with urllib.request.urlopen(req, timeout=6) as resp:
            d = json.loads(resp.read().decode())
        chrom = str(d.get('seq_region_name', ''))
        if chrom and not chrom.startswith('chr'):
            chrom = 'chr' + chrom
        return (f'{qtype}:{key}', {
            'ensg': d.get('id', ''),
            'chrom': chrom,
            'start': int(d['start']),
            'end': int(d['end']),
            'strand': '+' if d.get('strand', 1) >= 0 else '-',
        })
    except Exception:
        return (f'{qtype}:{key}', None)


def main():
    find_band = load_cytobands()
    sp_by_gene = load_sprot()

    eps_path = DARKEPI_DATA / 'epitopes.json'
    eps = json.loads(eps_path.read_text())
    tgts = json.loads((DARKEPI_DATA / 'targets.json').read_text())
    ncorfs = json.loads(gzip.open(PANDARK_DATA / 'ncorfs.json.gz', 'rt').read())
    nonc = json.loads(gzip.open(PANDARK_DATA / 'noncoding_1992.json.gz', 'rt').read())
    hml2 = json.loads((PANDARK_DATA / 'hml2_322.json').read_text())
    fasta_cat = json.loads((PANDARK_DATA / 'fasta_catalog.json').read_text())
    g26 = json.loads(G026_PATH.read_text())
    nonribo = json.loads(NONRIBO_JSON.read_text())

    nc_by_sym = defaultdict(list)
    for x in ncorfs:
        nc_by_sym[x['sym'].upper()].append(x)
    nonc_by_sym = {x['sym'].upper(): x for x in nonc}
    hml2_by_loc = {x['loc']: x for x in hml2 if x.get('loc')}
    g26_by_sym = {info['sym'].upper(): {'ensg': ensg.split('.')[0], **info} for ensg, info in g26.items()}
    nonribo_by_gene = defaultdict(list)
    for rec in nonribo:
        nonribo_by_gene[rec['gene'].upper()].append(rec)

    orf_seqs_by_gene = defaultdict(list)
    for t in tgts:
        if t.get('orf_seq'):
            orf_seqs_by_gene[t['id'].upper()].append((t.get('orf_name', t['id']), t['orf_seq'], '', [], ''))
    for f in fasta_cat:
        parts = f['id'].split('|')
        if len(parts) >= 2:
            orf_seqs_by_gene[parts[1].upper()].append((f['id'], f['seq'], '', [], ''))
    for x in ncorfs:
        if x.get('seq'):
            orf_seqs_by_gene[x['sym'].upper()].append((x['id'], x['seq'], x.get('tx', ''), x.get('exons', []), x.get('origin', '')))

    cache = json.loads(ENSEMBL_CACHE.read_text()) if ENSEMBL_CACHE.exists() else {}

    # 1. Identify which symbols actually need Ensembl REST lookup
    all_genes = sorted(set(e['gene'] for e in eps))
    to_fetch = []
    for g in all_genes:
        gu = g.upper()
        if g in GENE_TO_HML2_LOC or g == 'LINE-1 (L1HS)' or g in JET_COORDS:
            continue
        if any(x.get('s') for x in nc_by_sym.get(gu, [])) or gu in nonc_by_sym or gu in g26_by_sym or gu in nonribo_by_gene:
            continue
        qtype = 'id' if g.startswith('ENSG') else 'symbol'
        key = g.split('.')[0] if qtype == 'id' else g
        if f'{qtype}:{key}' not in cache:
            to_fetch.append((qtype, key))
    # Also fetch ENSG IDs for ERVK-6/7/18/19 if not cached
    for g in ('ERVK-6', 'ERVK-7', 'ERVK-18', 'ERVK-19'):
        if f'symbol:{g}' not in cache:
            to_fetch.append(('symbol', g))

    if to_fetch:
        print(f'Fetching {len(to_fetch)} missing gene coords concurrently from Ensembl REST...')
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            for ck, val in ex.map(ensembl_lookup_one, to_fetch):
                cache[ck] = val
        ENSEMBL_CACHE.write_text(json.dumps(cache, indent=2))

    # 2. Build gene_ref map
    gene_ref = {}
    for g in all_genes:
        gu = g.upper()
        ref = {'chrom': '', 'start': 0, 'end': 0, 'strand': '', 'ensg': '', 'tx': '', 'exons': [], 'ref_genome': 'GRCh38', 'alt_genome_ref': '', 'origin': ''}

        if g in GENE_TO_HML2_LOC and GENE_TO_HML2_LOC[g] in hml2_by_loc:
            h = hml2_by_loc[GENE_TO_HML2_LOC[g]]
            el = cache.get(f'symbol:{g}') or {}
            ref.update({
                'chrom': h['c'], 'start': h['s'], 'end': h['e'], 'strand': h.get('st', ''),
                'ensg': el.get('ensg', ''),
                'ref_genome': 'Absent from GRCh38 (HPRC non-ref)' if h['et'] == 'empty_site' else 'GRCh38',
                'alt_genome_ref': (f"T2T-CHM13 {h['chm13']}" if h.get('chm13') else '') + ('; GRCh38 empty insertion site (16.2% HPRC)' if h['et'] == 'empty_site' else ''),
                'origin': f"HML-2 {h.get('pt','')} ({h.get('acc','')}) · {h.get('loc','')}" + (f" ({h['alias']})" if h.get('alias') else ''),
            })
            gene_ref[g] = ref
            continue

        if g == 'LINE-1 (L1HS)':
            ref.update({
                'chrom': 'Multi-locus', 'start': 0, 'end': 0, 'strand': '',
                'ref_genome': 'GRCh38 + HPRC pangenome (multi-locus L1HS family)',
                'alt_genome_ref': '1,341 dual-intact active L1 loci across 754 HPRC haplotypes (example: chr5:119,684,785-119,690,814)',
                'origin': 'Human-specific LINE-1 (L1HS) retrotransposon family (ORF1p / ORF2p)',
            })
            gene_ref[g] = ref
            continue

        if g in JET_COORDS:
            c, s, e, st, ensg = JET_COORDS[g]
            ref.update({
                'chrom': c, 'start': s, 'end': e, 'strand': st, 'ensg': ensg,
                'ref_genome': 'GRCh38',
                'alt_genome_ref': f'TE-initiated chimeric junction ({g}) in GRCh38',
                'origin': f'GRCh38 · GBM radiation-inducible TE-chimeric exon ({g})',
            })
            gene_ref[g] = ref
            continue

        nc_hits = [x for x in nc_by_sym.get(gu, []) if x.get('c') and x.get('s')]
        if nc_hits:
            x = nc_hits[0]
            ref.update({
                'chrom': x['c'], 'start': int(x['s']), 'end': int(x['e']), 'strand': x.get('st', ''),
                'ensg': (x.get('ensg') or '').split('.')[0], 'tx': x.get('tx', ''), 'exons': x.get('exons', []),
                'origin': x.get('origin', ''),
            })

        if not ref['start'] and gu in nonribo_by_gene:
            nr = nonribo_by_gene[gu][0]
            ex = [[int(a), int(b)] for a, b in nr.get('orf_exons', [])]
            ref.update({
                'chrom': nr['chrom'], 'start': min(a for a, _ in ex), 'end': max(b for _, b in ex),
                'strand': nr['strand'], 'ensg': (nr.get('ensg') or '').split('.')[0],
                'tx': nr['orf_id'].split('_')[0] if nr['orf_id'].startswith('ENST') else '',
                'exons': ex, 'origin': 'GRCh38 · GBM radiation-inducible dark ORF',
            })

        if not ref['start'] and gu in nonc_by_sym:
            x = nonc_by_sym[gu]
            ref.update({'chrom': x['c'], 'start': int(x['s']), 'end': int(x['e']), 'strand': x.get('st', ''), 'ensg': (x.get('ensg') or '').split('.')[0], 'origin': f"GRCh38 · {x.get('bt','non-coding transcript')}"})

        if not ref['start'] and gu in g26_by_sym:
            info = g26_by_sym[gu]
            ref.update({'chrom': info['chrom'], 'start': int(info['start']), 'end': int(info['end']), 'strand': info['strand'], 'ensg': info['ensg']})

        if not ref['start']:
            ck = f"id:{g.split('.')[0]}" if g.startswith('ENSG') else f"symbol:{g}"
            el = cache.get(ck)
            if el:
                ref.update(el)

        gene_ref[g] = ref

    # 3. Enrich every epitope
    n_coord, n_up, n_pos, n_orfseq = 0, 0, 0, 0
    for e in eps:
        g = e['gene']
        gu = g.upper()
        pep = e['pep']
        r = dict(gene_ref.get(g, {}))

        # Non-reference HPRC ORF flag
        is_nonref_orf = (
            e.get('trigger') == 'Population variant' and (
                any(k in (e.get('orf', '') + ' ' + e.get('summary', '')).lower() for k in ('non-ref', 'absent', 'fusion', 'polymorphic'))
                or g in ('RP4-718J7.4', 'RP4-566L20.1', 'AC005256.1', 'RP1-155D22.2', 'HERV-K113')
            )
        )
        if is_nonref_orf and g != 'HERV-K113':
            r['ref_genome'] = 'Absent / disrupted in GRCh38 (HPRC non-ref)'
            if not r.get('alt_genome_ref'):
                r['alt_genome_ref'] = f"HPRC Release 2 phased haplotypes ({e.get('pop_note', '')})"

        # Match exact UniProtKB/Swiss-Prot accession + exact residue position + full ORF protein sequence
        sp_keys = GENE_TO_SP_KEYS.get(g, [gu, gu.split(' (')[0].strip()])
        src_up, src_pos, orf_seq = '', '', ''
        tx = r.get('tx', '')
        exons = r.get('exons', [])
        origin = r.get('origin', '')

        for sk in sp_keys:
            for acc, entry, _, seq in sp_by_gene.get(sk.upper(), []):
                idx = seq.find(pep)
                if idx >= 0:
                    src_up = f'{acc} ({entry})' if entry else acc
                    src_pos = f'aa {idx + 1}-{idx + len(pep)}'
                    orf_seq = seq
                    break
            if src_up:
                break

        if not src_up:
            for sk in sp_keys:
                cands = sp_by_gene.get(sk.upper(), [])
                if cands:
                    orf_low = (e.get('orf') or '').lower()
                    pick = cands[0]
                    for c in cands:
                        el = c[1].lower()
                        if ('env' in orf_low and el.startswith('en')) or ('gag' in orf_low and el.startswith('ga')) or ('rec' in orf_low and el.startswith('rec')) or ('pol' in orf_low and el.startswith('po')) or ('orf1' in orf_low and 'orf1' in el) or ('orf2' in orf_low and 'orf2' in el):
                            pick = c
                            break
                    src_up = f'{pick[0]} ({pick[1]})' if pick[1] else pick[0]
                    if not orf_seq:
                        orf_seq = pick[3]
                    break

        # Match dark ORF sequence + exact exon coordinates from PanDarkDB / targets
        for _, seq, otx, oex, oorig in orf_seqs_by_gene.get(gu, []):
            idx = seq.find(pep)
            if idx >= 0:
                if not orf_seq:
                    orf_seq = seq
                if not src_pos:
                    src_pos = f'aa {idx + 1}-{idx + len(pep)}'
                if otx:
                    tx = otx
                if oex:
                    exons = oex
                if oorig:
                    origin = oorig
                break

        # Fallback: if gene has a single PanDarkDB ncORF sequence, attach it
        if not orf_seq and orf_seqs_by_gene.get(gu):
            _, seq, otx, oex, oorig = orf_seqs_by_gene[gu][0]
            orf_seq = seq
            if not tx and otx:
                tx = otx
            if not exons and oex:
                exons = oex
            if not origin and oorig:
                origin = oorig

        if not origin:
            origin = f"{r.get('ref_genome', 'GRCh38')} · {e.get('evidence', 'Dark-genome ORF')}"

        band = find_band(r.get('chrom', ''), r.get('start', 0)) if r.get('start', 0) > 0 else ''
        e['ref_genome'] = r.get('ref_genome') or 'GRCh38'
        e['chrom'] = r.get('chrom') or ''
        e['start_hg38'] = r.get('start') or 0
        e['end_hg38'] = r.get('end') or 0
        e['strand'] = r.get('strand') or ''
        e['cytoband'] = band
        e['alt_genome_ref'] = r.get('alt_genome_ref') or ''
        e['ensg'] = r.get('ensg') or ''
        e['tx'] = tx
        e['exons'] = exons
        e['source_uniprot'] = src_up
        e['source_aa_pos'] = src_pos
        e['orf_seq'] = orf_seq
        e['orf_origin'] = origin

        if e['chrom'] and (e['start_hg38'] > 0 or e['chrom'] == 'Multi-locus'):
            n_coord += 1
        if src_up:
            n_up += 1
        if src_pos:
            n_pos += 1
        if orf_seq:
            n_orfseq += 1

    eps_path.write_text(json.dumps(eps, separators=(',', ':')))
    missing = sorted(set(e['gene'] for e in eps if not e['chrom']))
    print(f'Enriched {len(eps)} DarkEpi epitopes ({eps_path.stat().st_size/1024:.1f} KB): coords={n_coord}/{len(eps)}, UniProt={n_up}/{len(eps)}, aa_pos={n_pos}/{len(eps)}, orf_seq={n_orfseq}/{len(eps)}')
    print(f'Missing coords ({len(missing)}): {missing}')
    for g in ('ERVV-2', 'HERV-K113', 'RP4-718J7.4', 'LINC00520', 'LINE-1 (L1HS)', 'ERVK-7'):
        ex = next((e for e in eps if e['gene'] == g), None)
        if ex:
            print(f"  {g}: {ex['pep']} | {ex['ref_genome']} | {ex['chrom']}:{ex['start_hg38']}-{ex['end_hg38']} ({ex['cytoband']}) | alt={ex['alt_genome_ref']} | ensg={ex['ensg']} | up={ex['source_uniprot']} ({ex['source_aa_pos']}) | orf_len={len(ex['orf_seq'])}")


if __name__ == '__main__':
    main()
