#!/usr/bin/env python3
"""
STEP 2 - annotate which variants fall in a regulatory region or a TF binding site,
using Ensembl VEP (regulatory annotation). Input is the VCF from step 1.

Scope: human (GRCh38). Uses the Ensembl VEP web service (rest.ensembl.org).
Every variant is kept; regulatory information is added as extra columns.
The Ensembl release used is recorded in the VCF header.

Usage:
    python step2_vep_regulatory.py step1_output.vcf output_prefix

Output:
    output_prefix.vcf  - step 1 VCF, with REG and TFBS annotation added to INFO
    output_prefix.tsv  - table with these columns:
        CHROM POS ID REF ALT Gene Strand Region     (from step 1)
        In_regulatory_region   YES / NO
        Regulatory_type        promoter, enhancer, CTCF_binding_site,
                               TF_binding_site, open_chromatin_region
        Regulatory_ID          Ensembl regulatory feature ID (ENSR...)
        In_TF_binding_site     YES / NO  (TF motif hit or TF_binding_site feature)
        TF_motif               Ensembl motif ID
        Transcription_factors  TFs that bind that motif
        Motif_score_change     how the variant changes the motif score
                               (negative = weaker binding predicted)
"""
import json
import sys
import time
import urllib.error
import urllib.request

SERVER = "https://rest.ensembl.org"
SPECIES = "homo_sapiens"
BATCH = 200                # Ensembl limit per request
URL = f"{SERVER}/vep/{SPECIES}/region?regulatory=1"


def ensembl_release():
    """Ensembl release currently served by the REST API (recorded for reproducibility)."""
    try:
        with urllib.request.urlopen(f"{SERVER}/info/data?content-type=application/json",
                                    timeout=60) as r:
            return str(json.load(r)["releases"][0])
    except Exception:
        return "unknown"


def run_vep(variants):
    """Send one batch to Ensembl VEP, retrying if the server is busy."""
    body = json.dumps({"variants": variants}).encode()
    for attempt in range(6):
        req = urllib.request.Request(URL, data=body, method="POST", headers={
            "Content-Type": "application/json", "Accept": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(float(e.headers.get("Retry-After", 2 ** attempt)))
                continue
            sys.exit(f"VEP error {e.code}: {e.read().decode()[:300]}")
        except urllib.error.URLError:
            time.sleep(2 ** attempt)
    sys.exit("Could not reach rest.ensembl.org")


def join(values):
    vals = sorted({str(v) for v in values if v not in (None, "")})
    return ",".join(vals) if vals else "."


def regulatory_info(result):
    """Pull regulatory-region and TF-binding information out of one VEP result."""
    reg_types, reg_ids = set(), set()
    motifs, tfs, scores = set(), set(), set()

    for c in result.get("regulatory_feature_consequences", []):
        reg_types.add(c.get("biotype"))
        reg_ids.add(c.get("regulatory_feature_id"))

    for c in result.get("motif_feature_consequences", []):
        motifs.add(c.get("motif_feature_id"))
        tfs.update(c.get("transcription_factors") or [])
        if c.get("motif_score_change") is not None:
            scores.add(c.get("motif_score_change"))

    in_reg = bool(reg_types)
    in_tfbs = bool(motifs) or "TF_binding_site" in reg_types
    return {
        "In_regulatory_region": "YES" if in_reg else "NO",
        "Regulatory_type": join(reg_types),
        "Regulatory_ID": join(reg_ids),
        "In_TF_binding_site": "YES" if in_tfbs else "NO",
        "TF_motif": join(motifs),
        "Transcription_factors": join(tfs),
        "Motif_score_change": join(scores),
    }


COLS = ["In_regulatory_region", "Regulatory_type", "Regulatory_ID",
        "In_TF_binding_site", "TF_motif", "Transcription_factors", "Motif_score_change"]


def info_value(info, key):
    for item in info.split(";"):
        if item.startswith(key + "="):
            return item.split("=", 1)[1]
    return "."


def main(vcf_in, prefix):
    header, records = [], []
    with open(vcf_in) as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line)
            elif line.strip():
                records.append(line.rstrip("\n").split("\t"))

    release = ensembl_release()

    # Ensembl wants "18", not "chr18"
    queries = [f"{c[0].replace('chr', '')} {c[1]} {c[2]} {c[3]} {c[4]} . . ." for c in records]

    results = {}
    n = (len(queries) + BATCH - 1) // BATCH
    for i in range(n):
        for r in run_vep(queries[i * BATCH:(i + 1) * BATCH]):
            results[r["input"]] = r
        print(f"VEP batch {i + 1}/{n} done", file=sys.stderr)

    n_reg = n_tfbs = 0
    with open(prefix + ".vcf", "w") as vcf, open(prefix + ".tsv", "w") as tsv:
        for h in header:
            if h.startswith("#CHROM"):
                vcf.write(f"##step2_annotation=Ensembl VEP REST API regulatory=1, "
                          f"Ensembl release {release}, homo_sapiens GRCh38\n")
                vcf.write('##INFO=<ID=REG_TYPE,Number=.,Type=String,Description="Ensembl regulatory feature types overlapped (VEP)">\n')
                vcf.write('##INFO=<ID=REG_ID,Number=.,Type=String,Description="Ensembl regulatory feature IDs (VEP)">\n')
                vcf.write('##INFO=<ID=TFBS_TF,Number=.,Type=String,Description="Transcription factors whose binding motif is overlapped (VEP)">\n')
                vcf.write('##INFO=<ID=IN_REG,Number=0,Type=Flag,Description="Variant is in a regulatory region">\n')
                vcf.write('##INFO=<ID=IN_TFBS,Number=0,Type=Flag,Description="Variant is in a TF binding site">\n')
            vcf.write(h)
        tsv.write("\t".join(["CHROM", "POS", "ID", "REF", "ALT", "Gene", "Strand", "Region"] + COLS) + "\n")

        for c, q in zip(records, queries):
            res = results.get(q, {})
            reg = regulatory_info(res)
            n_reg += reg["In_regulatory_region"] == "YES"
            n_tfbs += reg["In_TF_binding_site"] == "YES"

            gene, region = info_value(c[7], "GENE"), info_value(c[7], "REGION")
            strand = info_value(c[7], "STRAND")
            tsv.write("\t".join(c[:5] + [gene, strand, region] + [reg[k] for k in COLS]) + "\n")

            extra = []
            if reg["In_regulatory_region"] == "YES":
                extra += ["IN_REG", f"REG_TYPE={reg['Regulatory_type']}", f"REG_ID={reg['Regulatory_ID']}"]
            if reg["In_TF_binding_site"] == "YES":
                extra += ["IN_TFBS"]
                if reg["Transcription_factors"] != ".":
                    extra += [f"TFBS_TF={reg['Transcription_factors']}"]
            if extra:
                c[7] = ";".join(extra) if c[7] in (".", "") else c[7] + ";" + ";".join(extra)
            vcf.write("\t".join(c) + "\n")

    print(f"Done (Ensembl release {release}): {len(records)} variants; {n_reg} in a regulatory region, "
          f"{n_tfbs} in a TF binding site -> {prefix}.vcf, {prefix}.tsv")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
