# RegVarFlow

**RegVarFlow** (regulatory variant workflow) is a Snakemake workflow that predicts how **non-coding variants of human genes** affect
gene regulation. You give it a VCF (or a CSV) of variants for any human gene. For each variant it reports:

- which **gene region** the variant falls in (CDS, 5′UTR, 3′UTR, intron, upstream, downstream, …)
- whether it lies in a **regulatory region or TF binding site** (Ensembl)
- for **3′UTR variants**: whether it changes **miRNA binding** (PolymiRTS + IntaRNA) or **mRNA folding** (RNAfold)
- for **other regulatory variants**: whether it **creates, disrupts, strengthens or weakens a TF binding site** (FIMO + JASPAR 2026), confirmed by experimental binding data (RegulomeDB ChIP-seq)

> **Scope:** human genome **GRCh38**, nuclear genes. **Mitochondrial variants are not supported yet** (they are skipped with a warning).

---

## Workflow

```
input VCF / CSV
   │
 Step 0  CSV → VCF (only for CSV input)
 Step 1  gene, region, strand                       Ensembl VEP
 Step 2  regulatory region / TF binding site        Ensembl VEP (regulatory)
 Step 3  split ───────────────┬────────────────────────────────┐
                              ▼                                ▼
                       3′UTR variants                 all other variants in a
                                                      regulatory region / TF site
 Step 4  REF / ALT sequences (25 bp + allele + 25 bp)  for both files
                              │                                │
 Step 5  PolymiRTS lookup ────┤                                │
           ├─ has miRNA(s) → Step 6  IntaRNA: miRNA binding REF vs ALT
           └─ no miRNA     → Step 7  RNAfold: MFE REF vs ALT   │
                                                               ▼
                                       Step 8  FIMO (JASPAR 2026 human) REF vs ALT,
                                               confirmed by RegulomeDB ChIP-seq
 Step 9  summary per sample
```

| Step | Script | What it does |
|---|---|---|
| 0 | `step0_csv_to_vcf.py` | Converts a CSV (`Chr, Pos, Ref, Alt`, …) to a sorted VCF |
| 1 | `step1_vep_gene_regions.py` | Gene, gene region and strand of every variant (canonical protein-coding transcript preferred) |
| 2 | `step2_vep_regulatory.py` | Flags variants in Ensembl regulatory features (promoter, enhancer, CTCF site, open chromatin) and TF binding motifs |
| 3 | `step3_split_variants.py` | Writes (a) all 3′UTR variants and (b) all other variants in a regulatory region or TF site |
| 4 | `step4_ref_alt_fasta.py` | REF and ALT sequences (±25 bp) on the genomic + strand; checks the VCF REF against the genome |
| 5 | `step5_polymirts.py` | Looks up 3′UTR rsIDs in PolymiRTS 3.0; checks that PolymiRTS describes the same allele change |
| 6 | `step6_intarna_mirna.py` | IntaRNA binding energy of each PolymiRTS miRNA to the REF and ALT **mRNA** (minus-strand genes are reverse-complemented) |
| 7 | `step7_rnafold_mfe.py` | RNAfold MFE and structure of REF vs ALT mRNA for 3′UTR variants without a PolymiRTS miRNA |
| 8 | `step8_fimo_regulomedb.py` | FIMO scan of REF and ALT; keeps motif hits overlapping the variant; TF reported only if RegulomeDB lists it as a ChIP-seq target at that position |
| 9 | `step9_summary.py` | Key numbers of all steps in one table |

---

## Installation

You need **conda** (or Miniforge/Mamba) and **Snakemake** (tested with 9.27):

```bash
conda create -n snakemake -c conda-forge -c bioconda snakemake
conda activate snakemake
git clone https://github.com/SaneeyaKal/regvarflow.git
cd regvarflow
```

All tools are installed automatically by Snakemake (`--use-conda`), with fixed versions:

| Tool | Version | Environment file |
|---|---|---|
| Python + requests + certifi | 3.12 / ≥ 2026.11.20 | `workflow/envs/python.yaml` |
| IntaRNA | 3.4.1 | `workflow/envs/intarna.yaml` |
| ViennaRNA (RNAfold) | 2.8.0 | `workflow/envs/viennarna.yaml` |
| MEME suite (FIMO) | 5.5.9 | `workflow/envs/meme.yaml` |

## Usage

1. List your input files in `config/config.yaml`:
   ```yaml
   samples:
     BCL2: "data/BCL2_variants.vcf"
     EGFR: "data/EGFR_variants.csv"
   ```
2. Run:
   ```bash
   snakemake -n                      # dry run: shows what will run
   snakemake --use-conda --cores 4   # run
   ```

The first run downloads the databases into `resources/` and builds the conda environments; later runs reuse them.

### Test run

`test/EGFR_test.vcf` contains 71 public dbSNP variants of EGFR (+ one mitochondrial variant to test skipping). It is the default sample in `config/config.yaml`:

```bash
snakemake --use-conda --cores 4
```

---

## Output (per sample, in `results/<sample>/`)

| File | Content |
|---|---|
| `step1.tsv` / `.vcf` | Gene, strand, region, consequence of every variant |
| `step2.tsv` / `.vcf` | + regulatory region / TF binding site annotation |
| `3UTR.vcf`, `regulatory.vcf` | The two variant groups from step 3 |
| `3UTR.fasta`, `regulatory.fasta` | REF and ALT sequences (header: `variant|REF/ALT|rsID|gene|region|strand=±`) |
| `3UTR_polymirts.tsv` | PolymiRTS status and miRNAs per 3′UTR variant |
| `3UTR_intarna.tsv` | **miRNA binding change** per variant–miRNA pair: E_REF, E_ALT, dE, effect (binding_lost / gained / weaker / stronger / no_change / no_binding), binding site, whether the site covers the variant |
| `3UTR_rnafold.tsv` | **Folding change**: MFE_REF, MFE_ALT, dMFE, effect (more_stable / less_stable / no_change), structure change (base-pair distance), dot-bracket structures |
| `regulatory.supported.tsv` | **Final TF result**: TF site created / disrupted / binding increased / decreased, supported by RegulomeDB ChIP-seq |
| `regulatory.all_changes.tsv` | All FIMO changes at the variants, before the RegulomeDB filter |
| `summary.tsv` | Key numbers of all steps |

Energies are in kcal/mol: more negative = stronger binding / more stable fold.

---

## Data sources and reproducibility

Each output records the versions it was made with (VCF headers, or the first `#` line of the TSV files).

| Source | Used in | Version / access |
|---|---|---|
| Ensembl VEP REST API | steps 1, 2, 4 | `rest.ensembl.org`; release recorded in output (tested: 116) |
| PolymiRTS 3.0 | step 5 | `compbio.uthsc.edu/miRSNP`, human file `target_miRSNP_human.txt` |
| miRBase | step 6 | current release (tested: 23.1) + releases 20 and 21 to translate old miRNA names via MIMAT accessions |
| JASPAR 2026 | step 8 | CORE vertebrates non-redundant; human motifs selected with the JASPAR API (tested: 857 motifs) |
| RegulomeDB | step 8 | `api.regulomedb.org`, queried by genomic position (GRCh38) |

**Internet access is needed** to: `rest.ensembl.org`, `compbio.uthsc.edu`, `www.mirbase.org`, `jaspar.elixir.no`, `api.regulomedb.org`.

Ensembl and RegulomeDB are queried online, so results can change slightly when those databases release new versions. Always report the versions written in your output files.

---

## Methods notes and limitations

- **Region per variant:** taken from the gene's canonical protein-coding transcript when there is one. Upstream/downstream = within 5,000 bp (`step1.distance`).
- **Strand:** sequences in step 4 are on the genomic + strand. Steps 6 and 7 convert them to the mRNA (reverse complement for minus-strand genes, T→U). FIMO (step 8) scans both DNA strands.
- **Sequence length:** steps 6–8 use 51 nt pieces (25 + allele + 25), so miRNA binding and folding are *local* predictions. Pairing with distant parts of the full mRNA is not modelled.
- **IntaRNA settings:** miRNA = query, seed in miRNA positions 2–8 with ≥ 6 bp (`--seedQRange=2-8 --seedBP=6`), miRNA unstructured (`--qAcc=N`).
- **PolymiRTS** dates from 2013: rsIDs created later are reported as `not_in_PolymiRTS` (not in the database, not "no miRNA"). Variants without an rsID cannot be looked up. If PolymiRTS describes a different ALT allele for the same rsID, `Allele_match = NO`.
- **FIMO:** p < 1e-4; only motif hits that overlap the variant are kept. Several JASPAR motifs can exist for one TF (e.g. CTCF), so a TF can appear on more than one row (see `Motif_ID`).
- **RegulomeDB support** = the TF is a ChIP-seq target at that position in at least one cell type. ChIP-seq peaks span a few hundred bases, so this confirms that the TF binds in the area. FIMO shows whether the variant touches its motif. RegulomeDB footprint TFs are reported separately; RegulomeDB PWM predictions are not used, because they are not independent of FIMO.

## Troubleshooting

- **SSL certificate error when downloading PolymiRTS:** the site needs the "emSign Root CA - G1" certificate, included in certifi ≥ 2026.11.20. The conda environments pin this; outside conda run `pip install -U certifi`.
- **All variants come out `intergenic`:** check that your VCF is on GRCh38.

## Licence

RegVarFlow is released under the [MIT Licence](LICENSE). The databases and tools it uses (Ensembl, PolymiRTS, miRBase, JASPAR, RegulomeDB, IntaRNA, ViennaRNA, MEME suite) have their own licences and terms of use; please cite them when you publish results.
