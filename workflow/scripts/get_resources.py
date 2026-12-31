#!/usr/bin/env python3
"""
Download the shared databases once, before any sample is processed.
Reuses the download code of steps 5, 6 and 8, so the files are exactly what
those steps expect.

Usage:
    python get_resources.py polymirts  resources/polymirts/target_miRSNP_human.txt
    python get_resources.py mirbase    resources/mirbase
    python get_resources.py jaspar     resources/jaspar
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

what, dest = sys.argv[1], sys.argv[2]

if what == "polymirts":
    from step5_polymirts import download_db
    if not os.path.exists(dest):
        download_db(dest)
    print(f"PolymiRTS 3.0 human database: {dest}")

elif what == "mirbase":
    from step6_intarna_mirna import MiRBase
    db = MiRBase(dest)              # downloads current + releases 20/21 if missing
    print(f"miRBase release {db.release}: {len(db.current)} human mature miRNAs in {dest}")

elif what == "jaspar":
    from step8_fimo_regulomedb import human_motif_file
    path, n = human_motif_file(dest)
    print(f"JASPAR 2026 human motifs: {n} in {path}")

else:
    sys.exit(__doc__)
