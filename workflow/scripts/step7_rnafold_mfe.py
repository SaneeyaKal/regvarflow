#!/usr/bin/env python3
"""
STEP 7 - does the variant change mRNA folding? (3'UTR variants with no
PolymiRTS miRNA)

For every 3'UTR variant that has NO miRNA in PolymiRTS (step 5 status
"not_in_PolymiRTS" or "no_rsID"), fold the REF and the ALT mRNA sequence
(step 4) with RNAfold (ViennaRNA - the same program the RNAfold web server
runs) and compare their minimum free energy (MFE).

Strand handling: step 4 sequences are on the genomic + strand. For minus-strand
genes they are reverse-complemented here, so RNAfold folds the real mRNA
(5'->3', U instead of T).

Usage:
    python step7_rnafold_mfe.py step5.tsv step4_3UTR.fasta output.tsv \
        [--threshold 1.0] [--temperature 37]

Output (one row per variant):
    Variant, rsID, Gene, Strand, PolymiRTS_status
    MFE_REF, MFE_ALT   minimum free energy in kcal/mol (more negative = more stable fold)
    dMFE(ALT-REF)      change caused by the variant
    Effect             more_stable / less_stable (|dMFE| >= threshold, default 1 kcal/mol)
                       or no_change
    Structure_change   base-pair distance between REF and ALT structures
                       (0 = same shape; larger = more of the fold is rearranged)
    Structure_REF, Structure_ALT   dot-bracket structures
    Seq_REF, Seq_ALT   mRNA sequences that were folded
"""
import argparse
import csv
import sys

import RNA

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
NO_MIRNA = {"not_in_PolymiRTS", "no_rsID"}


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
        key, kind = f[0], f[1]
        strand = f[-1].replace("strand=", "") if f[-1].startswith("strand=") else "."
        out.setdefault(key, {})[kind] = seq.upper()
        out[key]["strand"] = strand
    return out


def to_mrna(seq, strand):
    """Genomic + strand DNA -> mRNA (5'->3', U)."""
    if strand == "-":
        seq = seq.translate(COMP)[::-1]
    return seq.replace("T", "U")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("step5_tsv")
    p.add_argument("step4_fasta")
    p.add_argument("out")
    p.add_argument("--threshold", type=float, default=1.0,
                   help="minimum |dMFE| in kcal/mol to call a change (default 1.0)")
    p.add_argument("--temperature", type=float, default=37.0,
                   help="folding temperature in Celsius (default 37, same as the web server)")
    a = p.parse_args()

    md = RNA.md()
    md.temperature = a.temperature
    seqs = read_fasta(a.step4_fasta)

    rows, counts = [], {}
    for v in csv.DictReader(open(a.step5_tsv), delimiter="\t"):
        if v["PolymiRTS_status"] not in NO_MIRNA:
            continue
        key = f"{v['CHROM']}_{v['POS']}_{v['REF']}_{v['ALT']}"
        s = seqs.get(key)
        if not s or "REF" not in s or "ALT" not in s or s["strand"] not in "+-":
            print(f"WARNING: no usable REF/ALT sequence for {key}, skipped", file=sys.stderr)
            continue
        ref_rna, alt_rna = to_mrna(s["REF"], s["strand"]), to_mrna(s["ALT"], s["strand"])
        st_ref, e_ref = RNA.fold_compound(ref_rna, md).mfe()
        st_alt, e_alt = RNA.fold_compound(alt_rna, md).mfe()
        d = e_alt - e_ref
        effect = "more_stable" if d <= -a.threshold else "less_stable" if d >= a.threshold else "no_change"
        # base-pair distance only makes sense for equal lengths (SNVs)
        dist = str(RNA.bp_distance(st_ref, st_alt)) if len(st_ref) == len(st_alt) else "NA (indel)"
        counts[effect] = counts.get(effect, 0) + 1
        rows.append([key, v["ID"], v["Gene"], s["strand"], v["PolymiRTS_status"],
                     f"{e_ref:.2f}", f"{e_alt:.2f}", f"{d:.2f}", effect, dist,
                     st_ref, st_alt, ref_rna, alt_rna])

    with open(a.out, "w") as out:
        out.write(f"# RNAfold (ViennaRNA {RNA.__version__}); temperature {a.temperature} C; "
                  f"threshold {a.threshold} kcal/mol\n")
        out.write("\t".join(["Variant", "rsID", "Gene", "Strand", "PolymiRTS_status",
                             "MFE_REF", "MFE_ALT", "dMFE(ALT-REF)", "Effect", "Structure_change",
                             "Structure_REF", "Structure_ALT", "Seq_REF", "Seq_ALT"]) + "\n")
        for r in rows:
            out.write("\t".join(r) + "\n")

    print(f"{len(rows)} 3'UTR variants without PolymiRTS miRNA folded "
          f"(ViennaRNA {RNA.__version__}, {a.temperature} C)")
    for k in ("more_stable", "less_stable", "no_change"):
        print(f"  {k:12s} {counts.get(k, 0)}")
    print(f"Results -> {a.out}")


if __name__ == "__main__":
    main()
