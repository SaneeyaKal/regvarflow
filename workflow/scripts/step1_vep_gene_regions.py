#!/usr/bin/env python3
"""
STEP 1 - annotate the gene, gene region and strand of every variant in a VCF
using Ensembl VEP.

Scope: human (GRCh38) nuclear genes. Mitochondrial variants (chrM / MT) are not
supported yet and are skipped with a warning.

Uses the Ensembl VEP web service (rest.ensembl.org), so no local VEP install
or cache is needed. All other variants are kept.

Usage:
    python step1_vep_gene_regions.py input.vcf output_prefix [--distance 5000]

Output:
    output_prefix.vcf  - your VCF, with GENE, REGION, CONSEQUENCE and STRAND added to INFO;
                         the Ensembl release used is recorded in the header
    output_prefix.tsv  - table: CHROM POS ID REF ALT Gene Strand Region Consequence

Strand: + or - = strand of the gene's transcript used (needed later to turn the
genomic sequence into the mRNA sequence); . = intergenic.

Region values:
    CDS_nonsynonymous, CDS_synonymous, CDS_other, 5'UTR, 3'UTR, splice_site,
    splice_region, intron, exon_noncoding, noncoding_transcript, upstream,
    downstream, intergenic
"""
import argparse
import json
import sys
import time
import urllib.error
import urllib.request

SERVER = "https://rest.ensembl.org"
SPECIES = "homo_sapiens"
ASSEMBLY = "GRCh38"
BATCH = 200                # Ensembl limit per request
MITO = {"chrM", "chrMT", "M", "MT"}

# VEP consequence term -> gene region
REGION = {
    "missense_variant": "CDS_nonsynonymous", "stop_gained": "CDS_nonsynonymous",
    "stop_lost": "CDS_nonsynonymous", "start_lost": "CDS_nonsynonymous",
    "frameshift_variant": "CDS_nonsynonymous", "inframe_insertion": "CDS_nonsynonymous",
    "inframe_deletion": "CDS_nonsynonymous", "protein_altering_variant": "CDS_nonsynonymous",
    "synonymous_variant": "CDS_synonymous", "stop_retained_variant": "CDS_synonymous",
    "start_retained_variant": "CDS_synonymous",
    "coding_sequence_variant": "CDS_other", "incomplete_terminal_codon_variant": "CDS_other",
    "5_prime_UTR_variant": "5'UTR", "3_prime_UTR_variant": "3'UTR",
    "splice_acceptor_variant": "splice_site", "splice_donor_variant": "splice_site",
    "splice_region_variant": "splice_region", "splice_donor_5th_base_variant": "splice_region",
    "splice_donor_region_variant": "splice_region",
    "splice_polypyrimidine_tract_variant": "splice_region",
    "intron_variant": "intron",
    "non_coding_transcript_exon_variant": "exon_noncoding",
    "non_coding_transcript_variant": "noncoding_transcript",  # extra tag VEP adds to any hit in a non-coding RNA
    "upstream_gene_variant": "upstream", "downstream_gene_variant": "downstream",
    "intergenic_variant": "intergenic",
}
# when a variant hits several regions, report the most important one
PRIORITY = ["splice_site", "CDS_nonsynonymous", "CDS_synonymous", "CDS_other",
            "splice_region", "5'UTR", "3'UTR", "exon_noncoding", "intron",
            "noncoding_transcript", "upstream", "downstream", "intergenic"]


def ensembl_release():
    """Ensembl release currently served by the REST API (recorded for reproducibility)."""
    try:
        with urllib.request.urlopen(f"{SERVER}/info/data?content-type=application/json",
                                    timeout=60) as r:
            return str(json.load(r)["releases"][0])
    except Exception:
        return "unknown"


def region_of(terms):
    regions = {REGION.get(t, t) for t in terms}
    for r in PRIORITY:
        if r in regions:
            return r
    return sorted(regions)[0] if regions else "."


def run_vep(variants, distance):
    """Send one batch to Ensembl VEP, retrying if the server is busy."""
    url = f"{SERVER}/vep/{SPECIES}/region?canonical=1&symbol=1&distance={distance}"
    body = json.dumps({"variants": variants}).encode()
    for attempt in range(6):
        req = urllib.request.Request(url, data=body, method="POST", headers={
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


def pick(result):
    """
    Gene, region and strand for one variant. Transcript used, in order of preference:
    canonical protein-coding > any canonical > all transcripts.
    """
    tx = result.get("transcript_consequences", [])
    if not tx:
        return ".", "intergenic", "intergenic_variant", "."
    for pool in ([t for t in tx if t.get("canonical") and t.get("biotype") == "protein_coding"],
                 [t for t in tx if t.get("canonical")],
                 tx):
        if pool:
            best = min(pool, key=lambda t: PRIORITY.index(region_of(t["consequence_terms"]))
                       if region_of(t["consequence_terms"]) in PRIORITY else len(PRIORITY))
            strand = {1: "+", -1: "-"}.get(best.get("strand"), ".")
            return (best.get("gene_symbol") or best.get("gene_id") or ".",
                    region_of(best["consequence_terms"]),
                    "&".join(best["consequence_terms"]),
                    strand)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("vcf")
    p.add_argument("prefix")
    p.add_argument("--distance", type=int, default=5000,
                   help="bp around a gene counted as upstream/downstream (default 5000)")
    a = p.parse_args()

    header, records, skipped_mito = [], [], 0
    with open(a.vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line)
            elif line.strip():
                c = line.rstrip("\n").split("\t")
                if c[0] in MITO:
                    skipped_mito += 1
                    continue
                records.append(c)
    if skipped_mito:
        print(f"WARNING: skipped {skipped_mito} mitochondrial variants "
              f"(mitochondrial genes are not supported yet)", file=sys.stderr)

    release = ensembl_release()

    # Ensembl wants "18", not "chr18"
    queries = [f"{c[0].replace('chr', '')} {c[1]} {c[2]} {c[3]} {c[4]} . . ." for c in records]

    results = {}
    n = (len(queries) + BATCH - 1) // BATCH
    for i in range(n):
        for r in run_vep(queries[i * BATCH:(i + 1) * BATCH], a.distance):
            results[r["input"]] = r
        print(f"VEP batch {i + 1}/{n} done", file=sys.stderr)

    with open(a.prefix + ".vcf", "w") as vcf, open(a.prefix + ".tsv", "w") as tsv:
        for h in header:
            if h.startswith("#CHROM"):
                vcf.write(f"##step1_annotation=Ensembl VEP REST API, Ensembl release {release}, "
                          f"{SPECIES} {ASSEMBLY}, upstream/downstream distance {a.distance} bp\n")
                vcf.write('##INFO=<ID=GENE,Number=1,Type=String,Description="Gene (Ensembl VEP)">\n')
                vcf.write('##INFO=<ID=REGION,Number=1,Type=String,Description="Gene region (Ensembl VEP)">\n')
                vcf.write('##INFO=<ID=CONSEQUENCE,Number=1,Type=String,Description="VEP consequence term">\n')
                vcf.write('##INFO=<ID=STRAND,Number=1,Type=String,Description="Strand of the gene transcript: + or -, . if intergenic">\n')
            vcf.write(h)
        tsv.write("CHROM\tPOS\tID\tREF\tALT\tGene\tStrand\tRegion\tConsequence\n")

        for c, q in zip(records, queries):
            res = results.get(q)
            gene, region, csq, strand = pick(res) if res else (".", "not_annotated", ".", ".")
            tsv.write("\t".join(c[:5] + [gene, strand, region, csq]) + "\n")
            extra = f"GENE={gene};REGION={region};CONSEQUENCE={csq};STRAND={strand}"
            c[7] = extra if c[7] in (".", "") else c[7] + ";" + extra
            vcf.write("\t".join(c) + "\n")

    print(f"Done: {len(records)} variants annotated (Ensembl release {release}) "
          f"-> {a.prefix}.vcf, {a.prefix}.tsv")


if __name__ == "__main__":
    main()
