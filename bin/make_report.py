#!/usr/bin/env python3
"""Build a Markdown summary report (with figures) for the RNAmod-ONT pipeline.

Inputs are the directories produced by the pipeline:

* bed-dir   modkit bedMethyl files      (<sample>.bedmethyl)
* gene-dir  gene level tables           (<sample>.genes.tsv)
* diff-dir  differential tables         (<comparison>.tsv)

Sample and comparison names are recovered from the file names, which keeps
the Nextflow process itself simple. If matplotlib is not available the report
is still written, just without figures.
"""
from __future__ import annotations

import argparse
import math
import os
import statistics
from collections import Counter


# ---------------------------------------------------------------------------
# Input helpers
# ---------------------------------------------------------------------------
def read_bedmethyl(path):
    """Return per-site records and a Counter of modification calls per mod."""
    sites = []
    mod_counts = Counter()
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            try:
                record = {
                    "chrom": fields[0],
                    "pos": int(fields[1]),
                    "mod": fields[3],
                    "cov": int(fields[9]),
                    # modkit writes percent_modified (0-100); normalise to 0-1
                    "frac": float(fields[10]) / 100.0,
                    "n_mod": int(fields[11]),
                }
            except ValueError:
                continue
            sites.append(record)
            mod_counts[record["mod"]] += record["n_mod"]
    return sites, mod_counts


def read_tsv(path):
    """Read a TSV with a header row, skipping leading '#' comment lines."""
    rows = []
    header = None
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            if len(fields) == len(header):
                rows.append(dict(zip(header, fields)))
    return rows


def files_in(directory, suffix):
    return sorted(glob_suffix(directory, suffix))


def glob_suffix(directory, suffix):
    import glob

    return glob.glob(os.path.join(directory, "*" + suffix))


def stem(path, suffix):
    return os.path.basename(path)[: -len(suffix)] if path.endswith(suffix) else os.path.basename(path)


# ---------------------------------------------------------------------------
# Figures (optional)
# ---------------------------------------------------------------------------
def make_figures(sample_sites, diff_rows, fig_dir):
    """Create PNG figures. Returns a dict name -> path (empty without mpl)."""
    paths = {}
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return paths

    os.makedirs(fig_dir, exist_ok=True)

    def save(fig, name):
        path = os.path.join(fig_dir, name)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)
        paths[name.rsplit(".", 1)[0]] = path

    # Coverage distribution per sample
    fig, ax = plt.subplots(figsize=(6, 4))
    for name, sites in sample_sites.items():
        coverages = [site["cov"] for site in sites]
        if coverages:
            ax.hist(coverages, bins=50, histtype="step", label=name)
    ax.set_xlabel("Coverage per site")
    ax.set_ylabel("Number of sites (log)")
    ax.set_yscale("log")
    ax.legend(fontsize=8)
    save(fig, "coverage_distribution.png")

    # Fraction modified distribution per sample
    fig, ax = plt.subplots(figsize=(6, 4))
    for name, sites in sample_sites.items():
        fractions = [site["frac"] for site in sites]
        if fractions:
            ax.hist(fractions, bins=50, range=(0, 1), histtype="step", label=name)
    ax.set_xlabel("Fraction modified per site")
    ax.set_ylabel("Number of sites")
    ax.legend(fontsize=8)
    save(fig, "fraction_modified.png")

    # Volcano plot per comparison
    for name, rows in diff_rows.items():
        if not rows:
            continue
        deltas = [float(row["delta"]) for row in rows]
        significance = [-math.log10(max(float(row["q_value"]), 1e-300)) for row in rows]
        significant = [row.get("significant") == "1" for row in rows]
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.scatter(
            [d for d, s in zip(deltas, significant) if not s],
            [y for y, s in zip(significance, significant) if not s],
            s=8, alpha=0.35, label="not significant",
        )
        ax.scatter(
            [d for d, s in zip(deltas, significant) if s],
            [y for y, s in zip(significance, significant) if s],
            s=12, alpha=0.8, label="significant",
        )
        ax.axvline(0, color="grey", linewidth=0.8)
        ax.set_xlabel("Fraction difference (case - control)")
        ax.set_ylabel("-log10(q)")
        ax.set_title(name, fontsize=10)
        ax.legend(fontsize=8)
        save(fig, "volcano_%s.png" % name)
    return paths


# ---------------------------------------------------------------------------
# Markdown
# ---------------------------------------------------------------------------
def md_table(header, rows):
    lines = [
        "| " + " | ".join(header) + " |",
        "|" + "|".join(["---"] * len(header)) + "|",
    ]
    for row in rows:
        lines.append("| " + " | ".join(str(cell) for cell in row) + " |")
    return "\n".join(lines)


def format_counter(counter, limit=3):
    if not counter:
        return "-"
    return ", ".join("%s: %d" % item for item in counter.most_common(limit))


def build_markdown(args, sample_sites, sample_mods, gene_tables, diff_rows, figures):
    md_dir = os.path.dirname(os.path.abspath(args.out_md))
    lines = ["# RNA modification report", ""]
    lines.append(
        "Generated by **RNAmod-ONT** from modkit bedMethyl calls. "
        "Counts are per called position; fractions are modified reads over "
        "valid coverage."
    )
    lines.append("")

    # 1. Samples ---------------------------------------------------------
    lines += ["## 1. Samples", ""]
    rows = []
    for name, sites in sample_sites.items():
        coverage = [site["cov"] for site in sites]
        fractions = [site["frac"] for site in sites]
        rows.append(
            [
                name,
                len(sites),
                "%.0f" % (statistics.median(coverage) if coverage else 0),
                sum(site["n_mod"] for site in sites),
                "%.3f" % (sum(fractions) / len(fractions) if fractions else 0.0),
                format_counter(sample_mods[name]),
            ]
        )
    lines.append(
        md_table(
            ["Sample", "Sites", "Median coverage", "Modification calls",
             "Mean fraction", "Modifications"],
            rows,
        )
    )
    lines.append("")

    # 2. Landscape -------------------------------------------------------
    lines += ["## 2. Modification landscape", ""]
    if figures:
        for key, caption in (
            ("coverage_distribution", "Coverage per called site"),
            ("fraction_modified", "Fraction modified per site"),
        ):
            if key in figures:
                rel = os.path.relpath(figures[key], md_dir)
                lines += ["![%s](%s)" % (caption, rel), ""]
    else:
        lines += ["_matplotlib was not available, so no figures were generated._", ""]

    # 3. Top genes -------------------------------------------------------
    lines += ["## 3. Top modified genes per sample", ""]
    for name in sample_sites:
        lines += ["### %s" % name, ""]
        genes = gene_tables.get(name, [])
        if not genes:
            lines += ["_No annotated genes._", ""]
            continue
        top = sorted(genes, key=lambda row: -int(row.get("total_mod", 0)))[: args.top_n]
        lines.append(
            md_table(
                ["Gene", "Name", "Positions", "Called", "Modified", "Weighted fraction"],
                [
                    [
                        row.get("gene_id", "-"),
                        row.get("gene_name", "-"),
                        row.get("n_sites", "-"),
                        row.get("n_called_sites", "-"),
                        row.get("n_mod_sites", "-"),
                        row.get("weighted_fraction", "-"),
                    ]
                    for row in top
                ],
            )
        )
        lines.append("")

    # 4. Differential ----------------------------------------------------
    lines += ["## 4. Differential modification", ""]
    if not diff_rows:
        lines += ["_No comparisons were configured._", ""]
    for name, rows in diff_rows.items():
        significant = [row for row in rows if row.get("significant") == "1"]
        up = sum(1 for row in significant if float(row["delta"]) > 0)
        lines += ["### %s" % name, ""]
        lines.append(
            "%d positions tested, **%d significant** (%d up, %d down) "
            "at the configured q-value and delta thresholds."
            % (len(rows), len(significant), up, len(significant) - up)
        )
        lines.append("")
        volcano = figures.get("volcano_%s" % name)
        if volcano:
            lines += [
                "![Volcano %s](%s)" % (name, os.path.relpath(volcano, md_dir)),
                "",
            ]
        if significant:
            top = sorted(significant, key=lambda row: float(row["q_value"]))[: args.top_n]
            lines.append(
                md_table(
                    ["Chrom", "Pos", "Mod", "Strand", "Case fraction",
                     "Control fraction", "Delta", "q-value"],
                    [
                        [
                            row["chrom"], row["pos"], row["mod"], row["strand"],
                            row["case_frac"], row["control_frac"],
                            row["delta"], "%.3g" % float(row["q_value"]),
                        ]
                        for row in top
                    ],
                )
            )
        else:
            lines.append("_No significant positions._")
        lines.append("")

    lines += [
        "---",
        "",
        "## Methods notes",
        "",
        "* Alignment: Dorado (MM/ML tags preserved).",
        "* Modification calls: modkit pileup on the aligned modBAM.",
        "* Annotation: GTF exon overlap, gene-level aggregation of coverage and calls.",
        "* Differential: two-proportion z-test per position, Benjamini-Hochberg FDR.",
        "",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bed-dir", required=True)
    parser.add_argument("--gene-dir", required=True)
    parser.add_argument("--diff-dir", required=True)
    parser.add_argument("--fig-dir", required=True)
    parser.add_argument("--out-md", required=True)
    parser.add_argument("--top-n", type=int, default=20)
    args = parser.parse_args()

    sample_sites = {}
    sample_mods = {}
    for path in files_in(args.bed_dir, ".bedmethyl"):
        name = stem(path, ".bedmethyl")
        sample_sites[name], sample_mods[name] = read_bedmethyl(path)

    gene_tables = {}
    for path in files_in(args.gene_dir, ".genes.tsv"):
        name = stem(path, ".genes.tsv")
        gene_tables[name] = read_tsv(path)

    diff_rows = {}
    for path in files_in(args.diff_dir, ".tsv"):
        name = stem(path, ".tsv")
        rows = read_tsv(path)
        if rows:
            diff_rows[name] = rows

    os.makedirs(args.fig_dir, exist_ok=True)
    figures = make_figures(sample_sites, diff_rows, args.fig_dir)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_md)), exist_ok=True)
    with open(args.out_md, "w") as out:
        out.write(
            build_markdown(args, sample_sites, sample_mods, gene_tables, diff_rows, figures)
        )


if __name__ == "__main__":
    main()
