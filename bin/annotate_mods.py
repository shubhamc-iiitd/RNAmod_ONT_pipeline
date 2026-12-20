#!/usr/bin/env python3
"""Annotate modkit bedMethyl calls with gene features from a GTF.

Two tables are written:

* site level - one row per called position with the gene(s) it overlaps
* gene level - one row per gene aggregating coverage and modification calls

The GTF can be a genome or a transcriptome annotation: only the coordinate
system of the bedMethyl file and the GTF have to match.
"""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import defaultdict


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------
def parse_bedmethyl(path):
    """Yield records from a modkit bedMethyl file.

    modkit writes 18 tab-separated columns. The 0-based indices used here:
    0 chrom, 1 start, 2 end, 3 mod code, 5 strand, 9 coverage, 10 fraction, 11 n_mod
    Lines starting with '#' (the header) are skipped.
    """
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            try:
                yield {
                    "chrom": fields[0],
                    "start": int(fields[1]),
                    "end": int(fields[2]),
                    "mod": fields[3],
                    "strand": fields[5] if len(fields) > 5 else ".",
                    "coverage": int(fields[9]),
                    # modkit writes percent_modified (0-100); normalise to 0-1
                    "fraction": float(fields[10]) / 100.0,
                    "n_mod": int(fields[11]),
                }
            except ValueError:
                continue


def parse_attributes(field):
    """Turn a GTF attribute column into a dict."""
    attrs = {}
    for part in field.strip().split(";"):
        part = part.strip()
        if not part or " " not in part:
            continue
        key, value = part.split(" ", 1)
        attrs[key] = value.strip().strip('"')
    return attrs


def parse_gtf(path):
    """Return gene_id -> gene record, including exon intervals."""
    genes = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            feature = fields[2]
            if feature not in {"gene", "transcript", "exon"}:
                continue
            attrs = parse_attributes(fields[8])
            gene_id = attrs.get("gene_id") or attrs.get("gene")
            if not gene_id:
                continue
            start, end = int(fields[3]) - 1, int(fields[4])
            gene = genes.setdefault(
                gene_id,
                {
                    "gene_id": gene_id,
                    "gene_name": attrs.get("gene_name") or attrs.get("gene") or gene_id,
                    "chrom": fields[0],
                    "strand": fields[6],
                    "start": start,
                    "end": end,
                    "transcripts": set(),
                    "exons": [],
                },
            )
            gene["start"] = min(gene["start"], start)
            gene["end"] = max(gene["end"], end)
            if feature == "exon":
                gene["exons"].append((start, end))
            if attrs.get("transcript_id"):
                gene["transcripts"].add(attrs["transcript_id"])
            if feature == "gene" and attrs.get("gene_name"):
                gene["gene_name"] = attrs["gene_name"]
    return genes


# ---------------------------------------------------------------------------
# Interval index
# ---------------------------------------------------------------------------
def build_index(genes, use_exons=True):
    """chrom -> (sorted intervals, starts, prefix max ends) for fast overlap.

    Each interval is (start, end, gene_id). We index exons when available so
    that intronic sites are not assigned to a gene; genes without exons fall
    back to their overall span.
    """
    intervals = defaultdict(list)
    for gene in genes.values():
        spans = gene["exons"] if use_exons and gene["exons"] else [
            (gene["start"], gene["end"])
        ]
        for start, end in spans:
            intervals[gene["chrom"]].append((start, end, gene["gene_id"]))

    index = {}
    for chrom, items in intervals.items():
        items.sort()
        starts = [item[0] for item in items]
        prefix_max_end = []
        max_end = -1
        for _, end, _ in items:
            max_end = max(max_end, end)
            prefix_max_end.append(max_end)
        index[chrom] = (items, starts, prefix_max_end)
    return index


def query_index(index, chrom, position):
    """Return gene ids of intervals overlapping a 0-based position."""
    if chrom not in index:
        return []
    items, starts, prefix_max_end = index[chrom]
    i = bisect_right(starts, position) - 1
    hits = []
    while i >= 0 and prefix_max_end[i] > position:
        start, end, gene_id = items[i]
        if start <= position < end:
            hits.append(gene_id)
        i -= 1
    return sorted(set(hits))


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bedmethyl", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--sites-out", required=True)
    parser.add_argument("--genes-out", required=True)
    parser.add_argument(
        "--min-coverage",
        type=int,
        default=5,
        help="coverage needed for a site to count as covered (default 5)",
    )
    parser.add_argument(
        "--modified-threshold",
        type=float,
        default=0.5,
        help="fraction modified needed to count a site as modified (default 0.5)",
    )
    args = parser.parse_args()

    genes = parse_gtf(args.gtf)
    index = build_index(genes)

    aggregates = defaultdict(
        lambda: {
            "n_sites": 0,
            "n_called_sites": 0,
            "n_sites_covered": 0,
            "n_mod_sites": 0,
            "total_coverage": 0,
            "total_mod": 0,
            "sum_fraction": 0.0,
        }
    )

    with open(args.sites_out, "w") as out:
        out.write(
            "chrom\tstart\tend\tmod\tstrand\tcoverage\tfraction\tn_mod"
            "\tgene_ids\tgene_names\n"
        )
        for site in parse_bedmethyl(args.bedmethyl):
            hits = query_index(index, site["chrom"], site["start"])
            gene_names = [genes[g]["gene_name"] for g in hits]
            out.write(
                "%s\t%d\t%d\t%s\t%s\t%d\t%.4f\t%d\t%s\t%s\n"
                % (
                    site["chrom"],
                    site["start"],
                    site["end"],
                    site["mod"],
                    site["strand"],
                    site["coverage"],
                    site["fraction"],
                    site["n_mod"],
                    ",".join(hits) or ".",
                    ",".join(gene_names) or ".",
                )
            )
            for gene_id in hits:
                agg = aggregates[gene_id]
                agg["n_sites"] += 1
                if site["n_mod"] > 0:
                    agg["n_called_sites"] += 1
                if site["coverage"] >= args.min_coverage:
                    agg["n_sites_covered"] += 1
                    agg["total_coverage"] += site["coverage"]
                    agg["total_mod"] += site["n_mod"]
                    agg["sum_fraction"] += site["fraction"]
                    if site["fraction"] >= args.modified_threshold:
                        agg["n_mod_sites"] += 1

    def weighted_fraction(agg):
        if not agg["total_coverage"]:
            return 0.0
        return agg["total_mod"] / agg["total_coverage"]

    with open(args.genes_out, "w") as out:
        out.write(
            "gene_id\tgene_name\tchrom\tstart\tend\tstrand\tn_sites\tn_called_sites"
            "\tn_sites_covered\tn_mod_sites\ttotal_coverage\ttotal_mod"
            "\tweighted_fraction\tmean_fraction\n"
        )
        ordered = sorted(
            aggregates.items(),
            key=lambda item: (-item[1]["total_mod"], -item[1]["n_mod_sites"], item[0]),
        )
        for gene_id, agg in ordered:
            gene = genes[gene_id]
            mean_fraction = (
                agg["sum_fraction"] / agg["n_sites_covered"]
                if agg["n_sites_covered"]
                else 0.0
            )
            out.write(
                "%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t%.4f\n"
                % (
                    gene_id,
                    gene["gene_name"],
                    gene["chrom"],
                    gene["start"],
                    gene["end"],
                    gene["strand"],
                    agg["n_sites"],
                    agg["n_called_sites"],
                    agg["n_sites_covered"],
                    agg["n_mod_sites"],
                    agg["total_coverage"],
                    agg["total_mod"],
                    weighted_fraction(agg),
                    mean_fraction,
                )
            )


if __name__ == "__main__":
    main()
