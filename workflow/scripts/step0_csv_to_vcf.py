#!/usr/bin/env python3
"""
STEP 0 - convert a variant CSV (e.g. an IndiGenome export) into a VCF for VEP.

Expected CSV columns (header names, any order):
    Gene, Chr, Pos, Ref, Alt, dbSNP ID, Gene Function, Exonic Function, Allele Frequency
Only Chr, Pos, Ref, Alt are required; the rest are carried into INFO so the
original annotation stays with each variant.

Usage:
    python csv_to_vcf.py <in.csv> <out.vcf> [--assembly GRCh38]
"""
import argparse
import csv
import re

# GRCh38 chromosome lengths (for the VCF header)
GRCH38 = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259,
    "6": 170805979, "7": 159345973, "8": 145138636, "9": 138394717, "10": 133797422,
    "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718, "15": 101991189,
    "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415, "M": 16569,
}
BASES = re.compile(r"^[ACGTN]+$")


def clean(v):
    """INFO values can't contain spaces, ';', '=' or ','."""
    v = (v or "").strip()
    if v in ("", "."):
        return None
    return re.sub(r"[;=, ]+", "|", v)


def chrom_key(c):
    c2 = c.replace("chr", "")
    return (0, int(c2)) if c2.isdigit() else (1, c2)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("csv")
    p.add_argument("vcf")
    p.add_argument("--assembly", default="GRCh38")
    a = p.parse_args()

    records, skipped, seen = [], 0, set()
    with open(a.csv, newline="") as fh:
        for row in csv.DictReader(fh):
            row = {k.strip(): (v or "").strip() for k, v in row.items() if k}
            chrom, pos = row.get("Chr", ""), row.get("Pos", "")
            ref, alt = row.get("Ref", "").upper(), row.get("Alt", "").upper()
            if not (chrom and pos.isdigit() and BASES.match(ref) and BASES.match(alt)):
                skipped += 1
                continue
            key = (chrom, int(pos), ref, alt)
            if key in seen:
                skipped += 1
                continue
            seen.add(key)

            info = []
            af = row.get("Allele Frequency", "")
            if af and af != ".":
                info.append(f"AF={af}")
            for col, tag in (("Gene", "SRC_GENE"), ("Gene Function", "SRC_REGION"),
                             ("Exonic Function", "SRC_EXONIC")):
                v = clean(row.get(col))
                if v:
                    info.append(f"{tag}={v}")
            vid = row.get("dbSNP ID") or "."
            records.append((chrom, int(pos), vid if vid else ".", ref, alt, ";".join(info) or "."))

    records.sort(key=lambda r: (chrom_key(r[0]), r[1]))
    chroms = sorted({r[0] for r in records}, key=chrom_key)

    with open(a.vcf, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##reference={a.assembly}\n")
        out.write("##source=csv_to_vcf.py\n")
        for c in chroms:
            length = GRCH38.get(c.replace("chr", "")) if a.assembly == "GRCh38" else None
            out.write(f"##contig=<ID={c}" + (f",length={length}" if length else "") + ">\n")
        out.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency from source CSV">\n')
        out.write('##INFO=<ID=SRC_GENE,Number=1,Type=String,Description="Gene column from source CSV (| separates genes)">\n')
        out.write('##INFO=<ID=SRC_REGION,Number=1,Type=String,Description="Gene Function column from source CSV (original region annotation)">\n')
        out.write('##INFO=<ID=SRC_EXONIC,Number=1,Type=String,Description="Exonic Function column from source CSV">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, vid, ref, alt, info in records:
            out.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\tPASS\t{info}\n")

    print(f"csv_to_vcf: wrote {len(records)} variants to {a.vcf}; skipped {skipped} (invalid or duplicate rows)")


if __name__ == "__main__":
    main()
