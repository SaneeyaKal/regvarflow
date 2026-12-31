#!/usr/bin/env python3
"""
STEP 4 - make a FASTA of REF and ALT sequences for every variant in a VCF.

Each sequence = 25 bp left flank + allele + 25 bp right flank
    REF sequence: left flank + REF allele + right flank
    ALT sequence: left flank + ALT allele + right flank
(For a SNP both are 51 bp; for indels the ALT is shorter/longer.)

Positions, REF and ALT come straight from the VCF, so variants without an
rsID are included. Flanking DNA is fetched from Ensembl (human GRCh38, + strand),
using the same Ensembl sequence endpoint as the original flanks.py.

Sequences are written on the GENOMIC + strand (same orientation as the VCF).
The gene's strand (from step 1) is put in the header, so later steps can turn
minus-strand genes into the mRNA orientation. Mitochondrial variants are skipped.

Usage:
    python step4_ref_alt_fasta.py input.vcf output.fasta [--flank 25]

Header format:
    >chr18_63320270_A_G|REF|rsID|GENE|REGION|strand=-
    >chr18_63320270_A_G|ALT|rsID|GENE|REGION|strand=-
"""
import argparse
import sys
import time

import requests

SERVER = "https://rest.ensembl.org"
BATCH = 50          # Ensembl allows up to 50 regions per request
MITO = {"chrM", "chrMT", "M", "MT"}


def ensembl_release():
    """Ensembl release currently served by the REST API (recorded for reproducibility)."""
    try:
        r = requests.get(f"{SERVER}/info/data", headers={"Accept": "application/json"}, timeout=60)
        return str(r.json()["releases"][0])
    except Exception:
        return "unknown"


def fetch_sequences(regions):
    """Get + strand reference DNA for a list of 'chrom:start..end' regions."""
    seqs = {}
    for i in range(0, len(regions), BATCH):
        chunk = regions[i:i + BATCH]
        for attempt in range(6):
            r = requests.post(f"{SERVER}/sequence/region/human",
                              headers={"Content-Type": "application/json",
                                       "Accept": "application/json"},
                              json={"regions": chunk})
            if r.ok:
                break
            if r.status_code in (429, 500, 502, 503, 504):     # busy: wait and retry
                time.sleep(float(r.headers.get("Retry-After", 2 ** attempt)))
                continue
            sys.exit(f"Ensembl error {r.status_code}: {r.text[:300]}")
        else:
            sys.exit("Ensembl did not respond after several retries")
        for item in r.json():
            seqs[item["query"]] = item["seq"].upper()
        time.sleep(0.1)    # rate limiting, as in the original script
    return seqs


def info_value(info, key):
    for item in info.split(";"):
        if item.startswith(key + "="):
            return item.split("=", 1)[1]
    return "."


def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("vcf")
    p.add_argument("fasta")
    p.add_argument("--flank", type=int, default=25)
    a = p.parse_args()
    F = a.flank

    variants, skipped_mito = [], 0
    with open(a.vcf) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if c[0] in MITO:
                skipped_mito += 1
                continue
            chrom, pos, vid, ref, alt = c[0], int(c[1]), c[2], c[3].upper(), c[4].upper()
            ens_chrom = chrom.replace("chr", "")             # Ensembl uses "18", not "chr18"
            start = max(1, pos - F)                          # 25 bp before the allele
            end = pos + len(ref) - 1 + F                     # 25 bp after the REF allele
            region = f"{ens_chrom}:{start}..{end}:1"
            variants.append((chrom, pos, vid, ref, alt, region, start,
                             info_value(c[7], "GENE"), info_value(c[7], "REGION"),
                             info_value(c[7], "STRAND")))
    if skipped_mito:
        print(f"WARNING: skipped {skipped_mito} mitochondrial variants "
              f"(mitochondrial genes are not supported yet)", file=sys.stderr)
    release = ensembl_release()

    print(f"Fetching flanking sequence for {len(variants)} variants from Ensembl...", file=sys.stderr)
    seqs = fetch_sequences(sorted({v[5] for v in variants}))

    n_ok = 0
    mismatches = []
    with open(a.fasta, "w") as out:
        for chrom, pos, vid, ref, alt, region, start, gene, reg, strand in variants:
            seq = seqs.get(region)
            if seq is None:
                mismatches.append(f"{chrom}:{pos} no sequence returned")
                continue
            offset = pos - start                             # where the allele starts in seq
            left = seq[:offset]
            genome_ref = seq[offset:offset + len(ref)]
            right = seq[offset + len(ref):]

            # safety check: does the genome have the REF allele here?
            if genome_ref != ref:
                mismatches.append(f"{chrom}:{pos} VCF REF={ref} but genome has {genome_ref}")
                continue

            name = f"{chrom}_{pos}_{ref}_{alt}"
            tail = f"{vid}|{gene}|{reg}|strand={strand}"
            out.write(f">{name}|REF|{tail}\n{wrap(left + ref + right)}\n")
            out.write(f">{name}|ALT|{tail}\n{wrap(left + alt + right)}\n")
            n_ok += 1

    print(f"Done: {n_ok} variants -> {2 * n_ok} sequences (REF + ALT) in {a.fasta} "
          f"(Ensembl release {release}, GRCh38, genomic + strand)")
    if mismatches:
        print(f"Skipped {len(mismatches)} variants:")
        for m in mismatches:
            print("  " + m)


if __name__ == "__main__":
    main()
