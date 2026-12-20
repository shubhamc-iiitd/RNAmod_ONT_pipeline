#!/usr/bin/env python3
"""Differential modification between two modkit bedMethyl files.

For every position called in both samples (and covered enough in both) a
two-proportion z-test compares the fraction modified. P-values are corrected
with the Benjamini-Hochberg procedure across all tested positions.

The output TSV contains every tested position with a `significant` column
(1 when |delta| >= --min-delta and q <= --fdr), so it can feed both tables
and volcano plots downstream.
"""
from __future__ import annotations

import argparse
import math
import sys


def load_bedmethyl(path):
    """Return (chrom, pos, mod, strand) -> (coverage, n_mod, fraction)."""
    sites = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            try:
                key = (fields[0], int(fields[1]), fields[3], fields[5])
                # modkit writes percent_modified (0-100); normalise to 0-1
                sites[key] = (
                    int(fields[9]),
                    int(fields[11]),
                    float(fields[10]) / 100.0,
                )
            except ValueError:
                continue
    return sites


def two_proportion_test(n_case, cov_case, n_ctrl, cov_ctrl):
    """Two-sided z-test. Returns (z, p_value)."""
    if cov_case <= 0 or cov_ctrl <= 0:
        return 0.0, 1.0
    pooled = (n_case + n_ctrl) / (cov_case + cov_ctrl)
    if pooled <= 0.0 or pooled >= 1.0:
        return 0.0, 1.0
    se = math.sqrt(pooled * (1.0 - pooled) * (1.0 / cov_case + 1.0 / cov_ctrl))
    if se == 0.0:
        return 0.0, 1.0
    z = ((n_case / cov_case) - (n_ctrl / cov_ctrl)) / se
    p_value = math.erfc(abs(z) / math.sqrt(2.0))
    return z, min(1.0, p_value)


def bh_adjust(p_values):
    """Benjamini-Hochberg q-values."""
    n = len(p_values)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: p_values[i])
    q_values = [1.0] * n
    running_min = 1.0
    for rank in range(n - 1, -1, -1):
        index = order[rank]
        running_min = min(running_min, p_values[index] * n / (rank + 1))
        q_values[index] = min(1.0, running_min)
    return q_values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-bed", required=True)
    parser.add_argument("--control-bed", required=True)
    parser.add_argument("--case-label", default="case")
    parser.add_argument("--control-label", default="control")
    parser.add_argument("--min-coverage", type=int, default=10)
    parser.add_argument(
        "--min-mod-count",
        type=int,
        default=1,
        help="minimum combined modification calls across both samples "
        "before a position is tested (default 1)",
    )
    parser.add_argument("--min-delta", type=float, default=0.1)
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    case_sites = load_bedmethyl(args.case_bed)
    control_sites = load_bedmethyl(args.control_bed)

    rows = []
    for key in sorted(case_sites.keys() & control_sites.keys()):
        case_cov, case_mod, case_frac = case_sites[key]
        ctrl_cov, ctrl_mod, ctrl_frac = control_sites[key]
        if case_cov < args.min_coverage or ctrl_cov < args.min_coverage:
            continue
        if case_mod + ctrl_mod < args.min_mod_count:
            continue
        z, p_value = two_proportion_test(case_mod, case_cov, ctrl_mod, ctrl_cov)
        rows.append(
            {
                "chrom": key[0],
                "pos": key[1],
                "mod": key[2],
                "strand": key[3],
                "case_cov": case_cov,
                "case_mod": case_mod,
                "case_frac": case_frac,
                "control_cov": ctrl_cov,
                "control_mod": ctrl_mod,
                "control_frac": ctrl_frac,
                "delta": case_frac - ctrl_frac,
                "z": z,
                "p_value": p_value,
            }
        )

    q_values = bh_adjust([row["p_value"] for row in rows])
    for row, q_value in zip(rows, q_values):
        row["q_value"] = q_value
        row["significant"] = int(
            q_value <= args.fdr and abs(row["delta"]) >= args.min_delta
        )

    rows.sort(key=lambda row: (row["q_value"], row["p_value"]))

    columns = [
        "chrom", "pos", "mod", "strand",
        "case_cov", "case_mod", "case_frac",
        "control_cov", "control_mod", "control_frac",
        "delta", "z", "p_value", "q_value", "significant",
    ]
    with open(args.out, "w") as out:
        out.write(
            "# case=%s control=%s min_coverage=%d min_mod_count=%d "
            "min_delta=%g fdr=%g\n"
            % (args.case_label, args.control_label, args.min_coverage,
               args.min_mod_count, args.min_delta, args.fdr)
        )
        out.write("\t".join(columns) + "\n")
        for row in rows:
            out.write(
                "%s\t%d\t%s\t%s\t%d\t%d\t%.4f\t%d\t%d\t%.4f\t%.4f\t%.3f\t%.3g\t%.3g\t%d\n"
                % (
                    row["chrom"], row["pos"], row["mod"], row["strand"],
                    row["case_cov"], row["case_mod"], row["case_frac"],
                    row["control_cov"], row["control_mod"], row["control_frac"],
                    row["delta"], row["z"], row["p_value"], row["q_value"],
                    row["significant"],
                )
            )

    n_sig = sum(row["significant"] for row in rows)
    n_up = sum(1 for row in rows if row["significant"] and row["delta"] > 0)
    print(
        "%s vs %s: %d positions tested, %d significant (%d up, %d down)"
        % (args.case_label, args.control_label, len(rows), n_sig, n_up, n_sig - n_up),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
