
#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path
from collections import defaultdict
from urllib.parse import unquote

parser = argparse.ArgumentParser(description="Strict ORF integrity assessment")
parser.add_argument("--gff", required=True, help="Gene annotation GFF3")
parser.add_argument("--cds", required=True, help="Unfiltered CDS FASTA")
parser.add_argument("--name", required=True, help="Dataset name")
parser.add_argument("--outdir", required=True)
parser.add_argument("--min-aa", type=int, default=30)
args = parser.parse_args()

out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)
STOP = {"TAA", "TAG", "TGA"}

def parse_attrs(text):
    return {k: unquote(v) for item in text.split(";") if "=" in item
            for k, v in [item.split("=", 1)]}

def read_fasta(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
        if name is not None:
            yield name, "".join(parts).upper()

# Read gene-transcript relationships from GFF3.
genes, tx2genes, coding_tx = set(), {}, set()

with open(args.gff) as f:
    for line in f:
        if line.startswith("##FASTA"):
            break
        if not line.strip() or line.startswith("#"):
            continue
        a = line.rstrip("\n").split("\t")
        if len(a) != 9:
            raise ValueError(f"Invalid GFF3 record: {line[:100]}")
        attr = parse_attrs(a[8])

        if a[2] == "gene":
            gid = attr["ID"]
            if gid in genes:
                raise ValueError(f"Duplicate gene: {gid}")
            genes.add(gid)
        elif a[2] in ("mRNA", "transcript"):
            tid = attr["ID"]
            if tid in tx2genes:
                raise ValueError(f"Duplicate transcript: {tid}")
            tx2genes[tid] = attr["Parent"].split(",")
        elif a[2] == "CDS":
            coding_tx.update(attr["Parent"].split(","))

if coding_tx - set(tx2genes):
    raise ValueError(f"CDS without transcript: {list(coding_tx-set(tx2genes))[:5]}")

for tid in coding_tx:
    if set(tx2genes[tid]) - genes:
        raise ValueError(f"Transcript with unknown parent gene: {tid}")

# Independently assess every unfiltered CDS sequence.
seen, all_pass, length_pass = set(), set(), set()
rows = []

for tid, seq in read_fasta(args.cds):
    tid = unquote(tid)
    if tid in seen:
        raise ValueError(f"Duplicate CDS ID: {tid}")
    seen.add(tid)

    n = len(seq)
    start = seq.startswith("ATG")
    stop = n >= 3 and seq[-3:] in STOP
    frame = n % 3 == 0
    acgt = set(seq) <= set("ACGT")
    internal = sum(seq[i:i+3] in STOP for i in range(3, n-3, 3))
    strict = n >= 6 and start and stop and frame and acgt and internal == 0
    aa_length = n // 3 - 1 if strict else 0
    ge30 = strict and aa_length >= args.min_aa

    if strict:
        all_pass.add(tid)
    if ge30:
        length_pass.add(tid)

    rows.append([
        tid, n, seq[:3], seq[-3:], n % 3, internal,
        int(acgt), int(start), int(stop), int(strict),
        aa_length, int(ge30)
    ])

if seen != coding_tx:
    missing, extra = coding_tx-seen, seen-coding_tx
    raise ValueError(
        f"CDS/GFF3 identifiers do not match: "
        f"missing={len(missing)} {sorted(missing)[:5]}, "
        f"extra={len(extra)} {sorted(extra)[:5]}"
    )

gene_pass = {
    gid for tid in length_pass for gid in tx2genes[tid]
}

coding_genes = {
    gid for tid in coding_tx for gid in tx2genes[tid]
}

summary = [
    ("All annotated genes", len(genes)),
    ("Protein-coding genes", len(coding_genes)),
    ("Total CDS transcripts", len(seen)),
    ("Strict complete ORF", len(all_pass)),
    ("Strict complete ORF rate (%)", f"{100*len(all_pass)/len(seen):.2f}"),
    (f"Strict complete ORF >={args.min_aa}aa", len(length_pass)),
    (f"Strict complete ORF >={args.min_aa}aa rate (%)",
     f"{100*len(length_pass)/len(seen):.2f}"),
    (f"Genes with strict complete ORF >={args.min_aa}aa", len(gene_pass)),
    ("Gene-level strict ORF rate (%)",
     f"{100*len(gene_pass)/len(coding_genes):.2f}")
]

with open(out / f"{args.name}_strict_ORF_by_transcript.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow([
        "transcript_id", "CDS_length", "first3", "last3",
        "length_mod3", "internal_stop_count", "only_ACGT",
        "start_ATG", "terminal_STOP", "strict_sequence_check",
        "predicted_aa_length", "strict_ORF_ge_min_aa"
    ])
    w.writerows(rows)

with open(out / f"{args.name}_strict_ORF_summary.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["metric", "value"])
    w.writerows(summary)

print(f"\n=== {args.name} ===")
for metric, value in summary:
    print(f"{metric}: {value}")
print("Output:", out)

