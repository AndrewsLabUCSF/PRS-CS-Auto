#!/usr/bin/env python3
"""Create APOE-inclusive/excluded weights and format their PGS Catalog files."""

import argparse
from pathlib import Path


APOE_STATUSES = {"withAPOE", "noAPOE"}


def normalize_chromosome(chromosome):
    if chromosome.startswith("chr") or chromosome.startswith("CHR"):
        return chromosome[3:]
    return chromosome


def read_genotype_ids(path):
    variant_ids = set()
    with open(path, encoding="utf-8") as genotype_bim:
        for line_number, line in enumerate(genotype_bim, start=1):
            fields = line.split()
            if len(fields) < 2:
                raise ValueError(f"{path}:{line_number}: expected at least 2 BIM columns")
            variant_ids.add(fields[1])
    return variant_ids


def split_weights(input_path, genotype_bim, with_apoe_path, no_apoe_path,
                  chrom, start, end):
    if start > end:
        raise ValueError("APOE start coordinate must not exceed end coordinate")

    genotype_ids = read_genotype_ids(genotype_bim)
    target_chrom = normalize_chromosome(str(chrom))
    with_apoe_lines = []
    no_apoe_lines = []
    apoe_variant_ids = set()

    with open(input_path, encoding="utf-8") as weights:
        for line_number, line in enumerate(weights, start=1):
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                with_apoe_lines.append(line)
                no_apoe_lines.append(line)
                continue
            if len(fields) < 6:
                raise ValueError(f"{input_path}:{line_number}: expected at least 6 weight columns")
            try:
                position = int(fields[2])
            except ValueError as error:
                raise ValueError(
                    f"{input_path}:{line_number}: invalid chromosome position {fields[2]!r}"
                ) from error

            is_apoe = (
                normalize_chromosome(fields[0]) == target_chrom
                and start <= position <= end
            )
            with_apoe_lines.append(line)
            if is_apoe:
                apoe_variant_ids.add(fields[1])
            else:
                no_apoe_lines.append(line)

    if not apoe_variant_ids:
        raise ValueError(
            f"No PRS weights found in APOE interval "
            f"{chrom}:{start}-{end}; check the configured genome build and coordinates"
        )
    genotype_overlap = apoe_variant_ids & genotype_ids
    if not genotype_overlap:
        raise ValueError(
            "No weighted APOE variants remain in the HapMap3 genotype BIM; "
            "check variant IDs and genotype filtering"
        )

    for path, lines in (
        (with_apoe_path, with_apoe_lines),
        (no_apoe_path, no_apoe_lines),
    ):
        output_path = Path(path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text("".join(lines), encoding="utf-8")


def format_pgsc(input_path, output_path, cohort, dataset, phi, apoe_status,
                genome_build):
    if apoe_status not in APOE_STATUSES:
        raise ValueError(f"Unknown APOE status: {apoe_status}")

    output_lines = [
        f"#pgs_name={cohort}_phi{phi}_chrAll_{apoe_status}_pst_eff_a1_b0.5_phiauto\n",
        f"#trait_reported={dataset}\n",
        f"#genome_build={genome_build}\n",
        "#pgs_id=custom\n",
        "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\n",
    ]
    with open(input_path, encoding="utf-8") as weights:
        for line_number, line in enumerate(weights, start=1):
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            if len(fields) < 6:
                raise ValueError(f"{input_path}:{line_number}: expected at least 6 weight columns")
            output_lines.append(
                "\t".join((fields[0], fields[2], fields[3], fields[4], fields[5])) + "\n"
            )

    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(output_lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    split = commands.add_parser("split")
    split.add_argument("--input", required=True)
    split.add_argument("--genotype-bim", required=True)
    split.add_argument("--with-apoe", required=True)
    split.add_argument("--no-apoe", required=True)
    split.add_argument("--chrom", required=True)
    split.add_argument("--start", required=True, type=int)
    split.add_argument("--end", required=True, type=int)

    pgsc = commands.add_parser("format-pgsc")
    pgsc.add_argument("--input", required=True)
    pgsc.add_argument("--output", required=True)
    pgsc.add_argument("--cohort", required=True)
    pgsc.add_argument("--dataset", required=True)
    pgsc.add_argument("--phi", required=True)
    pgsc.add_argument("--apoe-status", required=True)
    pgsc.add_argument("--genome-build", required=True)

    args = parser.parse_args()
    if args.command == "split":
        split_weights(
            args.input, args.genotype_bim, args.with_apoe, args.no_apoe,
            args.chrom, args.start, args.end
        )
    else:
        format_pgsc(
            args.input, args.output, args.cohort, args.dataset, args.phi,
            args.apoe_status, args.genome_build
        )


if __name__ == "__main__":
    main()
