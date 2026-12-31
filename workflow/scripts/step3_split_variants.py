#!/usr/bin/env python3
"""
STEP 3 - split the step 2 VCF into two VCF files.

  File 1: all 3'UTR variants
  File 2: all other variants (every region except 3'UTR) that fall in a
          regulatory region OR a TF binding site (VEP annotation from step 2)

Uses the REGION tag from step 1 and the IN_REG / IN_TFBS flags from step 2.

Usage:
    python step3_split_variants.py step2_output.vcf utr3.vcf regulatory_non3utr.vcf
"""
import sys

UTR3 = "3'UTR"


def parse_info(info):
    tags, flags = {}, set()
    for item in info.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            tags[k] = v
        elif item and item != ".":
            flags.add(item)
    return tags, flags


def main(vcf_in, out_utr3, out_reg):
    n_total = n_utr3 = n_reg = 0
    counts = {}
    with open(vcf_in) as fh, open(out_utr3, "w") as f1, open(out_reg, "w") as f2:
        for line in fh:
            if line.startswith("#"):
                f1.write(line)
                f2.write(line)
                continue
            n_total += 1
            cols = line.rstrip("\n").split("\t")
            tags, flags = parse_info(cols[7])
            region = tags.get("REGION", ".")

            if region == UTR3:
                f1.write(line)
                n_utr3 += 1
            elif "IN_REG" in flags or "IN_TFBS" in flags:
                f2.write(line)
                n_reg += 1
                counts[region] = counts.get(region, 0) + 1

    print(f"Read {n_total} variants")
    print(f"  {out_utr3}: {n_utr3} 3'UTR variants")
    print(f"  {out_reg}: {n_reg} non-3'UTR variants in a regulatory region or TF binding site")
    for k, v in sorted(counts.items(), key=lambda x: -x[1]):
        print(f"      {k}: {v}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3])
