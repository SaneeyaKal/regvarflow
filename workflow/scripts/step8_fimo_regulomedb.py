#!/usr/bin/env python3
"""
STEP 8 - does the variant create, disrupt, strengthen or weaken a TF binding site?
(non-3'UTR regulatory variants)

1. Human TF motifs: JASPAR 2026 CORE vertebrates non-redundant (MEME format), keeping
   only human motifs, as listed by the JASPAR API (species 9606).
2. FIMO scans the REF and ALT sequence of every variant (step 4 FASTA; DNA, both
   strands) with p < 1e-4. Only hits that OVERLAP the variant are kept.
3. REF vs ALT, per motif and strand:
       hit only in ALT -> site_created
       hit only in REF -> site_disrupted
       hit in both     -> binding_increased / binding_decreased (FIMO score ALT vs REF)
                          or no_change (same score)
4. RegulomeDB is queried by genomic position (so variants without an rsID are
   included). A TF counts as supported when RegulomeDB lists it as a ChIP-seq target
   at that position (experimental binding). DNase footprint TFs are reported in a
   separate column.
5. A TF is reported for a variant only if FIMO finds a change AND RegulomeDB supports it.

Scope: human GRCh38.

Usage:
    python step8_fimo_regulomedb.py regulatory.vcf regulatory.fasta out_prefix \
        [--thresh 1e-4] [--fimo fimo] [--jaspar-dir jaspar] [--cache regulomedb_cache]

Output:
    out_prefix.all_changes.tsv   every FIMO motif change at a variant, with RegulomeDB columns
    out_prefix.supported.tsv     only the changes whose TF is supported by RegulomeDB ChIP-seq
                                 (the final result)
"""
import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import requests

JASPAR = "https://jaspar.elixir.no"
JASPAR_FILE = (f"{JASPAR}/download/data/2026/CORE/"
               "JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt")
REGULOME = "https://api.regulomedb.org/search"
FLANK = 25


# ---------------- 1. human JASPAR motifs ----------------
def human_motif_file(folder):
    os.makedirs(folder, exist_ok=True)
    full = os.path.join(folder, "jaspar2026.meme")
    human = os.path.join(folder, "jaspar2026_human.meme")
    if os.path.exists(human):
        return human, sum(1 for l in open(human) if l.startswith("MOTIF"))
    if not os.path.exists(full):
        print(f"Downloading {JASPAR_FILE}", file=sys.stderr)
        r = requests.get(JASPAR_FILE, timeout=180)
        r.raise_for_status()
        open(full, "w").write(r.text)
    r = requests.get(f"{JASPAR}/api/v1/matrix/", timeout=120, params={
        "collection": "CORE", "tax_group": "vertebrates", "tax_id": "9606",
        "version": "latest", "release": "2026", "page_size": 1000, "format": "json"})
    r.raise_for_status()
    human_ids = {x["matrix_id"] for x in r.json()["results"]}

    text = open(full).read()
    header, *blocks = re.split(r"(?=^MOTIF )", text, flags=re.M)
    kept = [b for b in blocks if b.split()[1] in human_ids]
    with open(human, "w") as out:
        out.write(header + "".join(kept))
    return human, len(kept)


# ---------------- 2. FIMO ----------------
def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = ""
        elif name:
            seqs[name] += line
    out = {}
    for header, seq in seqs.items():
        f = header.split("|")
        out.setdefault(f[0], {})[f[1]] = seq.upper()
    return out


def run_fimo(fimo, motifs, fasta, thresh):
    cmd = [fimo, "--text", "--thresh", str(thresh), motifs, fasta]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"FIMO failed:\n{' '.join(cmd)}\n{p.stderr[-1500:]}")
    return list(csv.DictReader((l for l in p.stdout.splitlines() if not l.startswith("#")),
                               delimiter="\t"))


def tf_names(motif_name):
    """JASPAR 'FOS::JUN' -> ['FOS', 'JUN'] (upper case for matching)."""
    return [t.strip().upper() for t in motif_name.split("::") if t.strip()]


# ---------------- 4. RegulomeDB ----------------
def regulome(chrom, pos, ref, alt, cache):
    """TF names RegulomeDB lists at this variant: (chip_seq set, footprint set, note)."""
    os.makedirs(cache, exist_ok=True)
    cfile = os.path.join(cache, f"{chrom}_{pos}_{ref}_{alt}.json"[:200])
    if os.path.exists(cfile):
        c = json.load(open(cfile))
        return set(c["chip"]), set(c["footprint"]), c["note"]

    def get(region):
        for attempt in range(5):
            try:
                r = requests.get(REGULOME, params={"regions": region, "genome": "GRCh38",
                                                   "format": "json"}, timeout=300)
                if r.status_code == 200:
                    return r.json()
            except requests.RequestException:
                pass
            time.sleep(2 ** attempt)
        sys.exit(f"RegulomeDB did not respond for {region}")

    c = chrom if chrom.startswith("chr") else "chr" + chrom
    region = f"{c}:{pos - 1}-{pos - 1 + len(ref)}"       # 0-based start, covers REF bases
    d = get(region)
    note = "position"
    if "summary" in d.get("@type", []):
        # several known alleles here: pick the one matching REF/ALT, then search by its SPDI
        vs = d.get("variants", [])
        if not vs:
            d, note = {}, "no_data"
        else:
            def trim(r, a):
                while r and a and r[0] == a[0]:
                    r, a = r[1:], a[1:]
                return r, a
            want = trim(ref, alt)
            match = [v for v in vs if trim(v["ref"], v["alt"]) == want or
                     (v["ref"], v["alt"]) == (ref, alt)]
            pick = (match or vs)[0]
            note = "spdi_exact" if match else "spdi_other_allele"
            d = get(pick["spdi"])
    chip, fp = set(), set()
    for rec in d.get("@graph", []):
        if rec.get("method") == "ChIP-seq":
            chip.update(t.upper() for t in rec.get("targets") or [])
        elif rec.get("method") == "footprints":
            fp.update(t.upper() for t in rec.get("targets") or [])
    tmp = f"{cfile}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump({"chip": sorted(chip), "footprint": sorted(fp), "note": note}, fh)
    os.replace(tmp, cfile)
    return chip, fp, note


def main():
    p = argparse.ArgumentParser()
    p.add_argument("vcf")
    p.add_argument("fasta")
    p.add_argument("prefix")
    p.add_argument("--thresh", type=float, default=1e-4)
    p.add_argument("--fimo", default="fimo")
    p.add_argument("--jaspar-dir", default="jaspar")
    p.add_argument("--cache", default="regulomedb_cache",
                   help="folder that stores RegulomeDB answers (lets reruns skip the queries)")
    p.add_argument("--threads", type=int, default=4, help="parallel RegulomeDB queries")
    a = p.parse_args()

    # variants
    variants = {}
    for line in open(a.vcf):
        if line.startswith("#") or not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)
        key = f"{c[0]}_{c[1]}_{c[3]}_{c[4]}"
        variants[key] = dict(chrom=c[0], pos=int(c[1]), id=c[2], ref=c[3].upper(),
                             alt=c[4].upper(), gene=info.get("GENE", "."),
                             region=info.get("REGION", "."))
    seqs = read_fasta(a.fasta)

    # 1. motifs
    motifs, n_motifs = human_motif_file(a.jaspar_dir)
    fimo_ver = subprocess.run([a.fimo, "--version"], capture_output=True, text=True).stdout.strip()
    print(f"JASPAR 2026 human motifs: {n_motifs}; FIMO {fimo_ver}; p < {a.thresh}", file=sys.stderr)

    # 2. FIMO on all REF and ALT sequences at once (short ids: v<n>_REF / v<n>_ALT)
    keys = [k for k in variants if k in seqs and "REF" in seqs[k] and "ALT" in seqs[k]]
    missing = len(variants) - len(keys)
    fa = a.prefix + ".fimo_input.fa"
    with open(fa, "w") as out:
        for i, k in enumerate(keys):
            out.write(f">v{i}_REF\n{seqs[k]['REF']}\n>v{i}_ALT\n{seqs[k]['ALT']}\n")
    hits = run_fimo(a.fimo, motifs, fa, a.thresh) if keys else []
    os.remove(fa)

    # keep hits overlapping the variant; best hit per (variant, motif, strand, allele)
    best = {}
    for h in hits:
        vid, allele = h["sequence_name"].rsplit("_", 1)
        k = keys[int(vid[1:])]
        span_len = len(variants[k]["ref"] if allele == "REF" else variants[k]["alt"])
        s, e = int(h["start"]), int(h["stop"])
        if not (s <= FLANK + span_len and e >= FLANK + 1):
            continue
        tag = (k, h["motif_id"], h["motif_alt_id"], h["strand"])
        sc = float(h["score"])
        if tag not in best:
            best[tag] = {}
        if allele not in best[tag] or sc > best[tag][allele][0]:
            best[tag][allele] = (sc, float(h["p-value"]), h["matched_sequence"], f"{s}-{e}")

    # 3. REF vs ALT
    changes = []
    for (k, mid, mname, strand), al in best.items():
        r, x = al.get("REF"), al.get("ALT")
        if r and not x:
            eff, d = "site_disrupted", "."
        elif x and not r:
            eff, d = "site_created", "."
        else:
            diff = x[0] - r[0]
            eff = "binding_increased" if diff > 0 else "binding_decreased" if diff < 0 else "no_change"
            d = f"{diff:.2f}"
        changes.append((k, mid, mname, strand, r, x, eff, d))

    # 4. RegulomeDB for every variant that has a FIMO change
    need = sorted({c[0] for c in changes})
    print(f"Querying RegulomeDB for {len(need)} variants ...", file=sys.stderr)
    with ThreadPoolExecutor(a.threads) as ex:
        reg = dict(zip(need, ex.map(lambda k: regulome(variants[k]["chrom"], variants[k]["pos"],
                                                       variants[k]["ref"], variants[k]["alt"],
                                                       a.cache), need)))

    cols = ["Variant", "rsID", "Gene", "Region", "Motif_ID", "TF", "Strand",
            "REF_score", "REF_pvalue", "REF_site", "ALT_score", "ALT_pvalue", "ALT_site",
            "Score_change(ALT-REF)", "Effect", "RegulomeDB_ChIPseq_support",
            "RegulomeDB_footprint_support", "RegulomeDB_lookup"]
    meta = (f"# JASPAR 2026 CORE vertebrates non-redundant, human only ({n_motifs} motifs); "
            f"FIMO {fimo_ver}, p < {a.thresh}, hits overlapping the variant only; "
            f"RegulomeDB (api.regulomedb.org, GRCh38) ChIP-seq targets as support\n")
    n_sup, sup_var, eff_count = 0, set(), {}
    with open(a.prefix + ".all_changes.tsv", "w") as fa_, open(a.prefix + ".supported.tsv", "w") as fs:
        for f in (fa_, fs):
            f.write(meta + "\t".join(cols) + "\n")
        for k, mid, mname, strand, r, x, eff, d in sorted(changes, key=lambda c: (c[0], c[2])):
            v = variants[k]
            chip, fp, note = reg[k]
            tfs = tf_names(mname)
            chip_hit = [t for t in tfs if t in chip]
            fp_hit = [t for t in tfs if t in fp]
            row = [k, v["id"], v["gene"], v["region"], mid, mname, strand,
                   f"{r[0]:.2f}" if r else ".", f"{r[1]:.2e}" if r else ".", r[3] if r else ".",
                   f"{x[0]:.2f}" if x else ".", f"{x[1]:.2e}" if x else ".", x[3] if x else ".",
                   d, eff, ",".join(chip_hit) or "NO", ",".join(fp_hit) or "NO", note]
            fa_.write("\t".join(row) + "\n")
            if chip_hit and eff != "no_change":
                fs.write("\t".join(row) + "\n")
                n_sup += 1
                sup_var.add(k)
                eff_count[eff] = eff_count.get(eff, 0) + 1

    print(f"{len(keys)} variants scanned ({missing} without REF/ALT sequence skipped)")
    print(f"  FIMO motif changes at the variant: {len(changes)} "
          f"in {len({c[0] for c in changes})} variants")
    print(f"  supported by RegulomeDB ChIP-seq:  {n_sup} TF changes in {len(sup_var)} variants")
    for e in ("site_created", "site_disrupted", "binding_increased", "binding_decreased"):
        print(f"      {e:18s} {eff_count.get(e, 0)}")
    print(f"Results -> {a.prefix}.supported.tsv (final), {a.prefix}.all_changes.tsv (all FIMO changes)")


if __name__ == "__main__":
    main()
