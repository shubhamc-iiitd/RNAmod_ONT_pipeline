#!/usr/bin/env python3
"""Generate a tiny synthetic direct-RNA dataset with known m6A sites.

Writes (relative to the repository root):

  assets/test/ref/toy.fa           3 transcripts, 1200 bp each
  assets/test/ref/toy.gtf          matching annotation
  assets/test/reads/<sample>.sam  reads with MM/ML m6A tags
  assets/test/samplesheet.csv
  assets/test/comparisons.csv
  assets/test/expected_sites.tsv  ground truth for every planted site

Three modification sites are planted per transcript:

  * a differential site (control ~5%, treated ~90%)
  * a shared site       (both ~80%)
  * a weak site         (both ~10%)

The SAM files are converted to sorted BAMs by test/make_toy_data.sh.
"""
from __future__ import annotations

import os
import random

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF_DIR = os.path.join(ROOT, "assets", "test", "ref")
READ_DIR = os.path.join(ROOT, "assets", "test", "reads")

TX_NAMES = ["tx1", "tx2", "tx3"]
TX_LEN = 1200
READ_LEN = 400
READ_STEP = 25
REPLICATES = 2
SEED = 42

# (offset to search for an A, control probability, treated probability, label)
SITE_SPECS = [
    (150, 0.05, 0.90, "differential"),
    (600, 0.80, 0.80, "shared"),
    (1000, 0.10, 0.10, "weak"),
]

SAMPLES = ["control", "treated"]


def pick_a_position(sequence, near):
    for position in range(near, len(sequence)):
        if sequence[position] == "A":
            return position
    raise ValueError(f"no A found at or after {near}")


def write_fasta(transcripts):
    with open(os.path.join(REF_DIR, "toy.fa"), "w") as out:
        for name, sequence in transcripts.items():
            out.write(f">{name}\n")
            for start in range(0, len(sequence), 60):
                out.write(sequence[start:start + 60] + "\n")


def write_gtf():
    with open(os.path.join(REF_DIR, "toy.gtf"), "w") as out:
        for index, name in enumerate(TX_NAMES, start=1):
            gene = f"gene{index}"
            out.write(
                f'{name}\ttest\tgene\t1\t{TX_LEN}\t.\t+\t.\t'
                f'gene_id "{gene}"; gene_name "Gene{index}";\n'
            )
            out.write(
                f'{name}\ttest\ttranscript\t1\t{TX_LEN}\t.\t+\t.\t'
                f'gene_id "{gene}"; transcript_id "{name}";\n'
            )
            out.write(
                f'{name}\ttest\texon\t1\t{TX_LEN}\t.\t+\t.\t'
                f'gene_id "{gene}"; transcript_id "{name}";\n'
            )


def mm_ml_tags(modified):
    """modified: list of (0-based A index in the read, ML score)."""
    if not modified:
        return []
    modified = sorted(modified)
    indices = [index for index, _ in modified]
    fields = [str(indices[0])]
    for previous, current in zip(indices, indices[1:]):
        fields.append(str(current - previous - 1))
    mm = "MM:Z:A+a," + ",".join(fields) + ";"
    ml = "ML:B:C," + ",".join(str(score) for _, score in modified)
    return [mm, ml]


def main():
    os.makedirs(REF_DIR, exist_ok=True)
    os.makedirs(READ_DIR, exist_ok=True)

    rng = random.Random(SEED)
    transcripts = {
        name: "".join(rng.choice("ACGT") for _ in range(TX_LEN)) for name in TX_NAMES
    }
    write_fasta(transcripts)
    write_gtf()

    # Ground-truth sites per transcript.
    sites = {}
    for name, sequence in transcripts.items():
        sites[name] = []
        for near, control_p, treated_p, label in SITE_SPECS:
            position = pick_a_position(sequence, near)
            sites[name].append(
                {
                    "position": position,  # 0-based
                    "control": control_p,
                    "treated": treated_p,
                    "label": label,
                }
            )

    with open(os.path.join(ROOT, "assets", "test", "expected_sites.tsv"), "w") as out:
        out.write("transcript\tposition_1based\tcontrol_fraction\ttreated_fraction\tlabel\n")
        for name, transcript_sites in sites.items():
            for site in transcript_sites:
                out.write(
                    f"{name}\t{site['position'] + 1}\t{site['control']:.2f}"
                    f"\t{site['treated']:.2f}\t{site['label']}\n"
                )

    for sample in SAMPLES:
        sample_rng = random.Random(f"{SEED}-{sample}")
        path = os.path.join(READ_DIR, f"{sample}.sam")
        with open(path, "w") as out:
            out.write("@HD\tVN:1.6\tSO:unsorted\n")
            for name in TX_NAMES:
                out.write(f"@SQ\tSN:{name}\tLN:{TX_LEN}\n")

            for name, sequence in transcripts.items():
                for start in range(0, TX_LEN - READ_LEN + 1, READ_STEP):
                    end = start + READ_LEN
                    for replicate in range(REPLICATES):
                        read_sequence = sequence[start:end]
                        modified = []
                        for site in sites[name]:
                            if not start <= site["position"] < end:
                                continue
                            probability = site[sample]
                            if sample_rng.random() >= probability:
                                continue
                            a_index = read_sequence[: site["position"] - start].count("A")
                            modified.append((a_index, sample_rng.randint(180, 255)))
                        if not modified:
                            # modkit 0.6 skips reads without MM/ML tags, so give
                            # every read a canonical call (ML=0) on its first A.
                            modified = [(0, 0)]
                        tags = mm_ml_tags(modified)
                        read_name = f"{sample}_{name}_{start}_{replicate}"
                        out.write(
                            "\t".join(
                                [
                                    read_name,
                                    "0",
                                    name,
                                    str(start + 1),
                                    "60",
                                    f"{READ_LEN}M",
                                    "*",
                                    "0",
                                    "0",
                                    read_sequence,
                                    "I" * READ_LEN,
                                ]
                                + tags
                            )
                            + "\n"
                        )

    with open(os.path.join(ROOT, "assets", "test", "samplesheet.csv"), "w") as out:
        out.write("sample,bam,pod5,aligned\n")
        for sample in SAMPLES:
            out.write(
                f"{sample},assets/test/reads/{sample}.bam,,true\n"
            )

    with open(os.path.join(ROOT, "assets", "test", "comparisons.csv"), "w") as out:
        out.write("name,case,control\ntreated_vs_control,treated,control\n")

    print(f"Wrote toy reference, SAM files and samplesheet under assets/test/")


if __name__ == "__main__":
    main()
