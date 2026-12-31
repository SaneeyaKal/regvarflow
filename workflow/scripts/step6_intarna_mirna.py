#!/usr/bin/env python3
"""
STEP 6 - does the variant change miRNA binding?

For each 3'UTR variant that PolymiRTS links to miRNAs (step 5), predict how
strongly each of those miRNAs binds the REF and the ALT mRNA sequence (step 4)
with IntaRNA, and compare the two binding energies.

Scope: human (miRBase "hsa-" mature miRNAs).

Inputs:
    step5 TSV   variants + PolymiRTS miRNAs        (step5_polymirts.py)
    step4 FASTA REF/ALT sequences with strand tag  (step4_ref_alt_fasta.py)
    miRBase     current mature.fa + releases 20/21 (to translate old names);
                downloaded once into --mirbase-dir if missing

Strand handling: step 4 sequences are on the genomic + strand. For genes on
the minus strand they are reverse-complemented here, so IntaRNA always sees the
real mRNA (5'->3', U instead of T). Plus-strand genes are used as they are.

IntaRNA settings (defaults, change with --intarna-args):
    miRNA = query, mRNA piece = target
    --seedQRange=2-8   seed must lie in miRNA positions 2-8 (canonical seed region)
    --seedBP=6         at least 6 base pairs in the seed
    --qAcc=N           miRNA treated as unstructured (it is held open by Argonaute)

Usage:
    python step6_intarna_mirna.py step5.tsv step4_3UTR.fasta output.tsv \
        [--mirbase-dir mirbase] [--threshold 1.0] [--intarna IntaRNA]

Output (one row per variant-miRNA pair):
    Variant, rsID, Gene, Strand, miRNA (PolymiRTS name), miRBase_name (current name),
    Allele_match (from step 5),
    E_REF, E_ALT          binding energy in kcal/mol (more negative = stronger;
                          0 = no binding predicted)
    dE (ALT-REF)          change caused by the variant
    Effect                stronger_binding / weaker_binding / binding_gained /
                          binding_lost / no_change / no_binding
                          (stronger/weaker need |dE| >= threshold, default 1 kcal/mol)
    Site_REF, Site_ALT    where the miRNA binds on the 51 nt mRNA piece (start-end)
    Covers_variant_REF/ALT  YES if the predicted binding site includes the variant base(s)
"""
import argparse
import csv
import os
import re
import subprocess
import sys
import tempfile

import requests

DEFAULT_ARGS = "--seedQRange=2-8 --seedBP=6 --qAcc=N"
FLANK = 25
COMP = str.maketrans("ACGTUacgtu", "TGCAAtgcaa")


# ---------------- inputs ----------------
MIRBASE = "https://www.mirbase.org"
OLD_RELEASES = ("20", "21")   # PolymiRTS 3.0 era, used only to translate old miRNA names


def download(url, path):
    print(f"Downloading {url} -> {path}", file=sys.stderr)
    r = requests.get(url, timeout=180)
    r.raise_for_status()
    with open(path, "w") as fh:
        fh.write(r.text)


def read_mature(path):
    """name -> (MIMAT accession, sequence) for human mature miRNAs."""
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            f = line[1:].split()
            name = f[0] if f[0].startswith("hsa-") else None
            if name:
                out[name] = [f[1], ""]
        elif name:
            out[name][1] += line.upper().replace("T", "U")
    return {k: tuple(v) for k, v in out.items()}


def mirbase_release():
    try:
        txt = requests.get(f"{MIRBASE}/download/README/", timeout=60).text
        m = re.search(r"Release\s+([0-9.]+)", txt)
        return m.group(1) if m else "unknown"
    except Exception:
        return "unknown"


class MiRBase:
    """
    Current miRBase sequences + translation of old (PolymiRTS-era) names.
    Old names are matched through their MIMAT accession, which never changes when a
    miRNA is renamed (e.g. hsa-miR-217 -> hsa-miR-217-5p, hsa-miR-636 -> hsa-miR-636-3p).
    """
    def __init__(self, folder):
        os.makedirs(folder, exist_ok=True)
        cur = os.path.join(folder, "mature.fa")
        if not os.path.exists(cur):
            download(f"{MIRBASE}/download/mature.fa", cur)
        self.current = read_mature(cur)
        self.acc2name = {acc: n for n, (acc, _) in self.current.items()}
        self.old = {}
        for rel in OLD_RELEASES:
            path = os.path.join(folder, f"mature_v{rel}.fa")
            if not os.path.exists(path):
                download(f"{MIRBASE}/download_version_files/{rel}/mature.fa", path)
            for n, (acc, _) in read_mature(path).items():
                self.old.setdefault(n, acc)
        self.release = mirbase_release()

    def lookup(self, name):
        """Returns (current_name, sequence, note) or (None, None, reason)."""
        old_acc = self.old.get(name)
        if name in self.current:
            acc, seq = self.current[name]
            if old_acc and old_acc != acc:      # same name now means a different miRNA
                new = self.acc2name.get(old_acc)
                if new:
                    return new, self.current[new][1], f"renamed ({name} -> {new})"
                return None, None, "removed from miRBase"
            return name, seq, "same name"
        if old_acc:
            new = self.acc2name.get(old_acc)
            if new:
                return new, self.current[new][1], f"renamed ({name} -> {new})"
            return None, None, "removed from miRBase"
        return None, None, "name not found in miRBase"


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


# ---------------- IntaRNA ----------------
def run_intarna(intarna, mirna_seq, targets, extra_args):
    """targets: dict id -> RNA seq. Returns dict id -> (E, start, end)."""
    with tempfile.TemporaryDirectory() as d:
        tfile = os.path.join(d, "t.fa")
        with open(tfile, "w") as fh:
            for tid, s in targets.items():
                fh.write(f">{tid}\n{s}\n")
        cmd = [intarna, "-q", mirna_seq, "-t", tfile, "--outMode=C",
               "--outCsvCols=id1,E,start1,end1", "-n", "1"] + extra_args.split()
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0:
            sys.exit(f"IntaRNA failed:\n{' '.join(cmd)}\n{p.stderr[:1000]}")
    res = {}
    for row in csv.DictReader(p.stdout.splitlines(), delimiter=";"):
        res[row["id1"]] = (float(row["E"]), int(row["start1"]), int(row["end1"]))
    return res


def classify(e_ref, e_alt, thr):
    if e_ref == 0 and e_alt == 0:
        return "no_binding"
    if e_ref == 0:
        return "binding_gained"
    if e_alt == 0:
        return "binding_lost"
    d = e_alt - e_ref
    if d <= -thr:
        return "stronger_binding"
    if d >= thr:
        return "weaker_binding"
    return "no_change"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("step5_tsv")
    p.add_argument("step4_fasta")
    p.add_argument("out")
    p.add_argument("--mirbase-dir", default="mirbase",
                   help="folder for miRBase files (downloaded once if missing)")
    p.add_argument("--threshold", type=float, default=1.0,
                   help="minimum |dE| in kcal/mol to call stronger/weaker binding (default 1.0)")
    p.add_argument("--intarna", default="IntaRNA", help="path to the IntaRNA program")
    p.add_argument("--intarna-args", default=DEFAULT_ARGS)
    a = p.parse_args()

    mb_db = MiRBase(a.mirbase_dir)
    seqs = read_fasta(a.step4_fasta)
    ver = subprocess.run([a.intarna, "--version"], capture_output=True, text=True).stdout.split("\n")[0]

    unmatched, renamed, rows, n_var = {}, {}, [], 0
    for v in csv.DictReader(open(a.step5_tsv), delimiter="\t"):
        if v["PolymiRTS_status"] != "found_with_miRNA":
            continue
        key = f"{v['CHROM']}_{v['POS']}_{v['REF']}_{v['ALT']}"
        if key not in seqs or "REF" not in seqs[key] or "ALT" not in seqs[key]:
            print(f"WARNING: no REF/ALT sequence for {key} in {a.step4_fasta}", file=sys.stderr)
            continue
        strand = seqs[key]["strand"]
        if strand not in "+-":
            print(f"WARNING: unknown strand for {key}, skipped", file=sys.stderr)
            continue
        n_var += 1
        ref_rna = to_mrna(seqs[key]["REF"], strand)
        alt_rna = to_mrna(seqs[key]["ALT"], strand)
        # variant base(s) sit right after the 25 nt flank in both orientations
        ref_span = (FLANK + 1, FLANK + len(v["REF"]))
        alt_span = (FLANK + 1, FLANK + len(v["ALT"]))

        mirnas = sorted(set(v["miRNAs_allele1"].split(",") + v["miRNAs_allele2"].split(",")) - {"."})
        for m in mirnas:
            mb, mseq, note = mb_db.lookup(m)
            if mb is None:
                unmatched[m] = note
                continue
            if note != "same name":
                renamed[m] = mb
            res = run_intarna(a.intarna, mseq, {"REF": ref_rna, "ALT": alt_rna}, a.intarna_args)
            e_ref, s_ref, t_ref = res.get("REF", (0.0, 0, 0))
            e_alt, s_alt, t_alt = res.get("ALT", (0.0, 0, 0))

            def covers(s, t, span):
                return "YES" if s and s <= span[1] and t >= span[0] else ("NO" if s else ".")

            rows.append([key, v["ID"], v["Gene"], strand, m, mb, v.get("Allele_match", "."),
                         f"{e_ref:.2f}", f"{e_alt:.2f}", f"{e_alt - e_ref:.2f}",
                         classify(e_ref, e_alt, a.threshold),
                         f"{s_ref}-{t_ref}" if s_ref else ".", f"{s_alt}-{t_alt}" if s_alt else ".",
                         covers(s_ref, t_ref, ref_span), covers(s_alt, t_alt, alt_span)])

    with open(a.out, "w") as out:
        out.write(f"# {ver}; miRBase release {mb_db.release}; settings: {a.intarna_args}; "
                  f"threshold {a.threshold} kcal/mol\n")
        out.write("\t".join(["Variant", "rsID", "Gene", "Strand", "miRNA", "miRBase_name",
                             "Allele_match", "E_REF", "E_ALT", "dE(ALT-REF)", "Effect",
                             "Site_REF", "Site_ALT", "Covers_variant_REF", "Covers_variant_ALT"]) + "\n")
        for r in rows:
            out.write("\t".join(r) + "\n")

    eff = {}
    for r in rows:
        eff[r[10]] = eff.get(r[10], 0) + 1
    print(f"{n_var} variants, {len(rows)} variant-miRNA pairs tested with {ver}, "
          f"miRBase release {mb_db.release}")
    for k in ("stronger_binding", "weaker_binding", "binding_gained", "binding_lost",
              "no_change", "no_binding"):
        print(f"  {k:17s} {eff.get(k, 0)}")
    if renamed:
        print(f"  {len(renamed)} old PolymiRTS names matched to their current miRBase name "
              f"(via MIMAT accession): " + ", ".join(f"{k}->{v}" for k, v in sorted(renamed.items())))
    if unmatched:
        print(f"  {len(unmatched)} miRNAs not tested: " +
              ", ".join(f"{k} ({v})" for k, v in sorted(unmatched.items())))
    print(f"Results -> {a.out}")


if __name__ == "__main__":
    main()
