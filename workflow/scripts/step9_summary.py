#!/usr/bin/env python3
"""
STEP 9 - one summary file per sample, collecting the key numbers of steps 1-8.

Usage:
    python step9_summary.py <results_dir_of_sample> <sample_name> summary.tsv

Output: a two-column table (Measure, Value), grouped by step.
"""
import csv
import os
import sys
from collections import Counter


def table(path):
    """Read a TSV (skipping '#' comment lines) as a list of dicts."""
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def vcf_count(path):
    return sum(1 for l in open(path) if l.strip() and not l.startswith("#")) if os.path.exists(path) else 0


def main(d, sample, out):
    rows = [("Sample", sample)]

    s1 = table(f"{d}/step1.tsv")
    rows += [("Step 1 - variants annotated", len(s1)),
             ("Step 1 - genes", ", ".join(sorted({r["Gene"] for r in s1} - {"."})) or ".")]
    for reg, n in Counter(r["Region"] for r in s1).most_common():
        rows.append((f"Step 1 - region: {reg}", n))

    s2 = table(f"{d}/step2.tsv")
    rows += [("Step 2 - in a regulatory region", sum(r["In_regulatory_region"] == "YES" for r in s2)),
             ("Step 2 - in a TF binding site", sum(r["In_TF_binding_site"] == "YES" for r in s2))]

    rows += [("Step 3 - 3'UTR variants", vcf_count(f"{d}/3UTR.vcf")),
             ("Step 3 - regulatory / TF variants (non-3'UTR)", vcf_count(f"{d}/regulatory.vcf"))]

    s5 = table(f"{d}/3UTR_polymirts.tsv")
    st = Counter(r["PolymiRTS_status"] for r in s5)
    rows += [("Step 5 - 3'UTR variants with PolymiRTS miRNA(s)", st.get("found_with_miRNA", 0)),
             ("Step 5 - rsID not in PolymiRTS", st.get("not_in_PolymiRTS", 0)),
             ("Step 5 - no rsID", st.get("no_rsID", 0))]

    s6 = table(f"{d}/3UTR_intarna.tsv")
    changed = {"binding_lost", "binding_gained", "weaker_binding", "stronger_binding"}
    on_site = [r for r in s6 if r["Effect"] in changed and "YES" in
               (r["Covers_variant_REF"], r["Covers_variant_ALT"])]
    rows.append(("Step 6 - variant-miRNA pairs tested (IntaRNA)", len(s6)))
    for e, n in Counter(r["Effect"] for r in s6).most_common():
        rows.append((f"Step 6 - {e}", n))
    rows += [("Step 6 - changed pairs with site on the variant", len(on_site)),
             ("Step 6 - variants with such a change", len({r["Variant"] for r in on_site}))]

    s7 = table(f"{d}/3UTR_rnafold.tsv")
    rows.append(("Step 7 - variants folded (RNAfold)", len(s7)))
    for e, n in Counter(r["Effect"] for r in s7).most_common():
        rows.append((f"Step 7 - {e}", n))

    s8 = table(f"{d}/regulatory.supported.tsv")
    rows += [("Step 8 - TF changes supported by RegulomeDB ChIP-seq", len(s8)),
             ("Step 8 - variants with a supported TF change", len({r["Variant"] for r in s8}))]
    for e, n in Counter(r["Effect"] for r in s8).most_common():
        rows.append((f"Step 8 - {e}", n))
    top = Counter(r["TF"] for r in s8).most_common(10)
    rows.append(("Step 8 - most frequent TFs", ", ".join(f"{t} ({n})" for t, n in top) or "."))

    with open(out, "w") as fh:
        fh.write("Measure\tValue\n")
        for k, v in rows:
            fh.write(f"{k}\t{v}\n")
    print(f"Summary -> {out}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
