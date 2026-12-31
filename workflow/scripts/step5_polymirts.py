#!/usr/bin/env python3
"""
STEP 5 - look up 3'UTR variants (by rsID) in the PolymiRTS 3.0 database and
report which ones have miRNAs associated with them.

PolymiRTS lists SNPs that change a miRNA target site in a 3'UTR:
an allele can create a new site, or destroy an existing one.

The full PolymiRTS human file (target_miRSNP_human.txt, ~190 MB) is downloaded
once and reused on later runs.

Usage:
    python step5_polymirts.py utr3.vcf output.tsv [--db polymirts/target_miRSNP_human.txt]

Output columns:
    CHROM POS ID REF ALT Gene
    PolymiRTS_status   found_with_miRNA / not_in_PolymiRTS / no_rsID
    Transcripts        RefSeq transcripts PolymiRTS lists for this SNP
    PolymiRTS_alleles  alleles as PolymiRTS writes them (mRNA strand; for genes on
                       the minus strand, like BCL2, these are the complement of REF/ALT)
    miRNAs_allele1     miRNAs with a target site when allele 1 is present
    miRNAs_allele2     miRNAs with a target site when allele 2 is present
    n_miRNAs           number of distinct miRNAs affected
    Function_class     C = creates a new site, D = disrupts a conserved site,
                       N = disrupts a non-conserved site, O = ancestral allele unknown
    Allele_match       YES = PolymiRTS alleles are the same change as the VCF REF/ALT
                       (complemented for minus-strand genes, using STRAND from step 1);
                       NO  = same rsID but PolymiRTS covers a different ALT allele
                       (multi-allelic rsID), so its miRNAs may not apply to this variant

Note: PolymiRTS 3.0 dates from 2013 (dbSNP of that time). rsIDs created later are
"not_in_PolymiRTS" - that means not in the database, not that no miRNA binds.
"""
import argparse
import os
import sys

import requests

DB_URL = "https://compbio.uthsc.edu/miRSNP/download/PolymiRTS3.0/target_miRSNP_human.txt"


def download_db(path):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    print(f"Downloading PolymiRTS human database (~190 MB) to {path} ...", file=sys.stderr)
    tmp = path + ".part"
    try:
        with requests.get(DB_URL, stream=True, timeout=120) as r:
            r.raise_for_status()
            with open(tmp, "wb") as out:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    out.write(chunk)
    except requests.exceptions.SSLError:
        sys.exit("SSL certificate error reaching compbio.uthsc.edu.\n"
                 "Fix: update the certificate list with:  pip install -U certifi\n"
                 "(the site's certificate needs the 'emSign Root CA - G1' root, "
                 "included in certifi 2026.11.20 and later)")
    os.replace(tmp, path)


def split(field):
    return [x for x in field.strip().strip('"').split("|") if x and x != "-"]


def load_db(path, wanted):
    """Read only the rows for the rsIDs we need."""
    hits = {}
    with open(path, errors="replace") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        i = {name: n for n, name in enumerate(cols)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(cols) - 1:
                continue
            rsid = f[i["SNPID"]]
            if rsid not in wanted:
                continue
            h = hits.setdefault(rsid, {"tx": set(), "alleles": set(), "mir1": set(),
                                       "mir2": set(), "func": set()})
            h["tx"].add(f[i["TransciptID"]])
            h["alleles"].add(f"{f[i['Allele1']]}/{f[i['Allele2']]}")
            h["mir1"].update(split(f[i["Allele1miR"]]))
            h["mir2"].update(split(f[i["Allele2miR"]]))
            h["func"].update(split(f[i["Allele1Func"]]) + split(f[i["Allele2Func"]]))
    return hits


def info_value(info, key):
    for item in info.split(";"):
        if item.startswith(key + "="):
            return item.split("=", 1)[1]
    return "."


COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def allele_match(ref, alt, strand, polymirts_alleles):
    """Is the PolymiRTS allele pair the same change as the VCF REF/ALT?"""
    if strand == "-":
        ref, alt = ref.translate(COMP)[::-1], alt.translate(COMP)[::-1]
    for pair in polymirts_alleles:
        a1, _, a2 = pair.partition("/")
        if {a1.upper(), a2.upper()} == {ref.upper(), alt.upper()}:
            return "YES"
    return "NO"


def j(s):
    return ",".join(sorted(s)) if s else "."


def main():
    p = argparse.ArgumentParser()
    p.add_argument("vcf")
    p.add_argument("out")
    p.add_argument("--db", default="polymirts/target_miRSNP_human.txt")
    a = p.parse_args()

    variants = []
    with open(a.vcf) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            variants.append((c[0], c[1], c[2], c[3], c[4], info_value(c[7], "GENE"),
                             info_value(c[7], "STRAND")))

    wanted = {v[2] for v in variants if v[2].startswith("rs")}

    if not os.path.exists(a.db):
        download_db(a.db)
    hits = load_db(a.db, wanted)

    counts = {"found_with_miRNA": 0, "not_in_PolymiRTS": 0, "no_rsID": 0}
    all_mirs = set()
    with open(a.out, "w") as out:
        out.write("CHROM\tPOS\tID\tREF\tALT\tGene\tPolymiRTS_status\tTranscripts\t"
                  "PolymiRTS_alleles\tmiRNAs_allele1\tmiRNAs_allele2\tn_miRNAs\tFunction_class\tAllele_match\n")
        n_mismatch = 0
        for chrom, pos, vid, ref, alt, gene, strand in variants:
            if not vid.startswith("rs"):
                status, h = "no_rsID", None
            elif vid in hits and (hits[vid]["mir1"] or hits[vid]["mir2"]):
                status, h = "found_with_miRNA", hits[vid]
            else:
                status, h = "not_in_PolymiRTS", None
            counts[status] += 1
            if h:
                mirs = h["mir1"] | h["mir2"]
                all_mirs |= mirs
                match = allele_match(ref, alt, strand, h["alleles"])
                n_mismatch += match == "NO"
                row = [status, j(h["tx"]), j(h["alleles"]), j(h["mir1"]), j(h["mir2"]),
                       str(len(mirs)), j(h["func"]), match]
            else:
                row = [status, ".", ".", ".", ".", "0", ".", "."]
            out.write("\t".join([chrom, pos, vid, ref, alt, gene] + row) + "\n")

    n = len(variants)
    print(f"{n} 3'UTR variants: {n - counts['no_rsID']} with rsID, {counts['no_rsID']} without")
    print(f"  found in PolymiRTS with miRNA(s): {counts['found_with_miRNA']}")
    print(f"  rsID not in PolymiRTS:            {counts['not_in_PolymiRTS']}")
    print(f"  distinct miRNAs involved:         {len(all_mirs)}")
    if n_mismatch:
        print(f"  WARNING: {n_mismatch} found rsIDs have a different ALT allele in PolymiRTS "
              f"(Allele_match = NO) - their miRNAs may not apply to your variant")
    print(f"Results -> {a.out}")


if __name__ == "__main__":
    main()
