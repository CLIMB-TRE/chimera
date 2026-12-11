#!/usr/bin/env python3

import numpy as np
import math
import csv
import sys
import pysam
import json
import jsonschema
from array import array
from itertools import groupby, islice


def generate_alignment_complexity(read: pysam.AlignedSegment) -> float:
    """
    Calculate the complexity of an aligned section of a read based on the proportion of consecutive identical bases.
    e.g. How many bases are the same as the previous base, divided by total bases - 1. AAAGAGA would have a complexity score of 0.285... (2/7).

    Parameters
    ----------
    read : pysam.AlignedSegment
        A pysam AlignedSegment object representing a read.

    Returns
    -------
    float
        Complexity score between 0 and 1, where 1 indicates high complexity and 0 indicates low complexity.
    """

    seq = read.query_alignment_sequence
    if not seq or len(seq) < 2:
        return 0.0  # No sequence or too short to determine complexity

    bases = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    same_base_count = int(np.count_nonzero(bases[1:] == bases[:-1]))
    complexity = 1 - (same_base_count / (len(seq) - 1))

    return complexity


def generate_bam_stats(bam_file: str) -> dict:
    """
    Get basic stats for each CHROM from a BAM file, specifically:
       1. the mean read BLAST-like identity with reference sequences.
       2. Duplication rate (percentage of reads which start and end at the same position as another read).
       3. Mean alignment length.
       4. Forward strand proportion (percentage of reads mapped to the forward strand) -> strand bias.

    Parameters
    ----------
    bam_file : str
        Path to the BAM file.

    Returns
    -------
    dict
        A dictionary where keys are reference names and values are stats dictionaries.

    Notes
    -----
    The BAM must be coordinate-sorted (as produced by the pipeline). This allows a single
    streaming pass in which each reference's per-read values are summarised and discarded as
    soon as the next reference starts, duplicates are counted per start position, and the
    unplaced unmapped reads at the end of the file are never read. A BAM whose header is not
    SO:coordinate, or whose records are out of order, is rejected.
    """

    bam = pysam.AlignmentFile(bam_file, "rb")

    sort_order = bam.header.to_dict().get("HD", {}).get("SO")
    if sort_order != "coordinate":
        print(
            f"ERROR: BAM {bam_file} must be coordinate-sorted (header SO:{sort_order}).",
            file=sys.stderr,
        )
        sys.exit(1)

    ref_names = bam.references
    out_stats = {}
    # query name -> reference id it aligned to, or -1 if it aligned to more than one reference
    query_ref = {}

    order_rid = -1  # last (reference_id, reference_start) seen, for the sort-order check
    order_start = -1
    stats = None  # accumulators for the current reference (created on its first mapped read)
    stats_rid = -1

    for read in bam:
        rid = read.reference_id
        if rid < 0:
            # Unplaced reads sort to the end of a coordinate-sorted BAM, so nothing mapped follows.
            break

        start = read.reference_start
        if rid != order_rid:
            if rid < order_rid:
                print(f"ERROR: BAM {bam_file} is not coordinate-sorted.", file=sys.stderr)
                sys.exit(1)
            order_rid = rid
            if stats is not None:
                out_stats[ref_names[stats_rid]] = _summarise_ref_stats(stats)
                stats = None
        elif start < order_start:
            print(f"ERROR: BAM {bam_file} is not coordinate-sorted.", file=sys.stderr)
            sys.exit(1)
        order_start = start

        if read.is_unmapped:
            continue

        if stats is None:
            stats_rid = rid
            stats = {
                "identities": array("d"),
                "alignment_length_total": 0,
                "read_length_total": 0,
                "alignment_proportions": array("d"),
                "alignment_complexities": array("d"),
                "duplicates": 0,
                "dup_start": -1,  # reference_start of the reads in dup_end_counts
                "dup_end_counts": {},  # reference_end -> count, for reads starting at dup_start
                "num_reads": 0,
                "forward_reads": 0,
            }
        stats["num_reads"] += 1

        try:
            nm_tag = int(read.get_tag("NM"))
        except Exception:
            print(f"NM tag not found for read, exiting:\n{read}", file=sys.stderr)
            sys.exit(1)

        try:
            aln_length = read.query_alignment_length
            if aln_length == 0:
                print(
                    f"Skipping read {read.query_name} with zero-length alignment (no SEQ present)",
                    file=sys.stderr,
                )
                stats["num_reads"] -= 1
                continue

            query_name = read.query_name
            seen_rid = query_ref.get(query_name)
            if seen_rid is None:
                query_ref[query_name] = stats_rid
            elif seen_rid != stats_rid:
                query_ref[query_name] = -1

            identity = ((aln_length - nm_tag) / aln_length) * 100

            # Reads sharing a start position are contiguous, so duplicates (identical start
            # and end) only need tracking for one start position at a time.
            if start != stats["dup_start"]:
                _flush_duplicates(stats)
                stats["dup_start"] = start
            dup_end_counts = stats["dup_end_counts"]
            end = read.reference_end
            dup_end_counts[end] = dup_end_counts.get(end, 0) + 1

            read_length = read.infer_read_length()
            stats["identities"].append(identity)
            stats["alignment_length_total"] += aln_length
            stats["read_length_total"] += read_length
            stats["alignment_proportions"].append(aln_length / read_length)
            stats["alignment_complexities"].append(generate_alignment_complexity(read))

            if not read.is_reverse:
                stats["forward_reads"] += 1

        except Exception as e:
            print(f"Error processing read:\n{read}\nError: {e}", file=sys.stderr)
            sys.exit(1)

    bam.close()

    if stats is not None:
        out_stats[ref_names[stats_rid]] = _summarise_ref_stats(stats)

    unique_mappers = {}
    for rid in query_ref.values():
        if rid >= 0:
            unique_mappers[rid] = unique_mappers.get(rid, 0) + 1
    del query_ref

    for rid, name in enumerate(ref_names):
        if name in out_stats:
            out_stats[name]["uniquely_mapped_reads"] = unique_mappers.get(rid, 0)

    return out_stats


def _flush_duplicates(stats: dict) -> None:
    """Add duplicate reads at the current start position to the running total, then reset."""
    stats["duplicates"] += sum(x for x in stats["dup_end_counts"].values() if x > 1)
    stats["dup_end_counts"] = {}


def _summarise_ref_stats(stats: dict) -> dict:
    """Reduce one reference's accumulated per-read values to its summary statistics."""
    _flush_duplicates(stats)

    if stats["num_reads"] == 0:
        # Every read on this reference was skipped (zero-length alignments), so there is
        # nothing to average: report zeros rather than dividing by zero.
        return {
            "num_reads": 0,
            "mean_identity": 0,
            "duplication_rate": 0,
            "mean_aln_length": 0,
            "forward_proportion": 0,
            "uniquely_mapped_reads": 0,
            "mean_read_length": 0,
            "mean_alignment_proportion": 0,
            "mean_alignment_complexity": 0,
        }

    duplicates = stats["duplicates"]
    if duplicates > 0:
        duplication_rate = round(
            (duplicates / stats["num_reads"] * 100),
            2,
        )
    else:
        duplication_rate = 0

    # Integer sums divided as np.float64 give exactly np.mean() of the per-read values, and
    # keep numpy's round() behaviour (which differs from Python's float round() at ties).
    mean_identity = round(np.mean(np.asarray(stats["identities"])), 2)
    mean_aln_length = round(
        np.float64(stats["alignment_length_total"]) / stats["num_reads"], 2
    )
    forward_proportion = round(
        stats["forward_reads"] / stats["num_reads"],
        2,
    )

    return {
        "num_reads": stats["num_reads"],
        "mean_identity": mean_identity if mean_identity > 0 else 0,
        "duplication_rate": duplication_rate if duplication_rate > 0 else 0,
        "mean_aln_length": mean_aln_length if mean_aln_length > 0 else 0,
        "forward_proportion": forward_proportion if forward_proportion > 0 else 0,
        "uniquely_mapped_reads": 0,
        "mean_read_length": round(
            np.float64(stats["read_length_total"]) / stats["num_reads"], 2
        ),
        "mean_alignment_proportion": round(
            np.mean(np.asarray(stats["alignment_proportions"])), 2
        ),
        "mean_alignment_complexity": round(
            np.mean(np.asarray(stats["alignment_complexities"])), 2
        ),
    }


def coverage_evenness(coverage: np.ndarray, num_points: int = 1000) -> int:
    """
    Compute coverage evenness score E (%) from per-base coverage.

    Parameters
    ----------
    coverage : numpy array
        Per-base coverage values (integers or floats).
    num_points : int, optional
        Number of grid points for numerical integration (default=1000).

    Returns
    -------
    E : int
        Evenness score as a percentage (0-100). Higher values indicate more even coverage.
        0% means all coverage is concentrated in a single position, while 100% means coverage is evenly distributed across all positions.
    """

    mean_cov = coverage.mean()

    if mean_cov == 0:
        return 0  # no coverage at all

    # Normalize coverage by mean
    norm_cov = coverage / mean_cov

    # Build thresholds between 0 and 1
    i_values = np.linspace(0, 1, num_points)

    # For each threshold i, compute fraction of bases >= i. With the values sorted, the number
    # of bases >= i is n minus the index of the first value >= i.
    norm_cov.sort()
    n = len(norm_cov)
    F_values = (n - np.searchsorted(norm_cov, i_values, side="left")) / n

    # Integrate F(i) over [0,1] using trapezoidal rule
    integral = np.trapezoid(F_values, i_values)

    # Convert to percentage
    E = math.floor(integral * 100)

    return E


DEPTH_PARSE_CHUNK_LINES = 200_000


def iter_depth_arrays(depth_tsv: str):
    """
    Read a depth TSV file one reference at a time, yielding its per-base coverage.

    Parameters
    ----------
    depth_tsv : str
        Path to the depth TSV file. The file should have three columns: reference name, position (1-based), and coverage. As produced by `samtools depth` with `-a` so that 0 depth positions are included.
        Each reference's lines must be contiguous, as samtools depth writes them.

    Yields
    ------
    tuple[str, np.ndarray]
        Reference name and a 1d array of coverage values, indexed by 0-based position and running to the
        highest position listed for that reference. Only one reference's array is held at a time.
    """

    seen_refs = set()

    with open(depth_tsv, "r") as f:
        for ref, lines in groupby(f, key=lambda line: line.split("\t", 1)[0]):
            if ref in seen_refs:
                print(
                    f"ERROR: Reference {ref} is not contiguous in depth TSV {depth_tsv}.",
                    file=sys.stderr,
                )
                sys.exit(1)
            seen_refs.add(ref)

            # Parse in bounded chunks so a long reference never holds all its lines as strings.
            chunks = []
            while True:
                chunk = list(islice(lines, DEPTH_PARSE_CHUNK_LINES))
                if not chunk:
                    break
                chunks.append(
                    np.loadtxt(
                        chunk,
                        dtype=np.int64,
                        delimiter="\t",
                        usecols=(1, 2),
                        comments=None,
                        ndmin=2,
                    )
                )
            pos_cov = np.concatenate(chunks) if len(chunks) > 1 else chunks[0]
            del chunks

            positions = pos_cov[:, 0]
            coverage = np.zeros(positions.max(), dtype=np.int64)
            coverage[positions - 1] = pos_cov[:, 1]  # Convert to 0-based index
            del pos_cov, positions

            yield ref, coverage



def alignment_stats(depth_array: np.ndarray, num_reads: int) -> dict:
    """Generate some basic stats from a depth array, including coverage evenness (E), mean depth, breadth at 1x and 10x, mapped reads, mapped bases.

    Args:
        depth_array (np.ndarray): Array of per-base coverage values.
        num_reads (int): Number of mapped reads for this reference.

    Returns:
        dict: A dictionary containing the computed alignment statistics.
    """
    stats = {
        "evenness_value": coverage_evenness(depth_array),
        "mean_depth": int(depth_array.mean()),
        "coverage_1x": int((depth_array > 0).sum() / len(depth_array) * 100),
        "coverage_10x": int((depth_array > 9).sum() / len(depth_array) * 100),
        "mapped_reads": num_reads,
        "mapped_bases": int(depth_array.sum()),
    }

    return stats


def reference_metadata_parser(database_metadata: str, keep_accessions=None) -> dict:
    """
    Parse a database metadata TSV file and return a dictionary with reference information.

    Parameters
    ----------
    database_metadata : str
        Path to the database metadata TSV file.
    keep_accessions : container of str, optional
        If given, only rows whose unique_accession is in it are kept, so memory does not
        scale with the size of the database.

    Returns
    -------
    dict
        A dictionary where keys are reference names and values are metadata dictionaries.
    """
    metadata_dict = {}

    with open(database_metadata, "r") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            accession = row["unique_accession"]
            if keep_accessions is None or accession in keep_accessions:
                metadata_dict[accession] = row

    return metadata_dict


def validate_scoring_matrix(scoring_matrix_path: str, json_schema_path: str) -> dict:
    """Validate the scoring matrix against a JSON schema and check range continuity.

    Args:
        scoring_matrix_path (str): path to the scoring matrix file
        json_schema_path (str): path to the JSON schema file

    Raises:
        jsonschema.ValidationError: If the scoring matrix does not conform to the JSON schema
        jsonschema.SchemaError: If the JSON schema itself is invalid
        ValueError: If any range has min >= max
        ValueError: If ranges are not contiguous
        ValueError: If an open-ended range is not the last one
    Returns:
        dict: The validated scoring matrix
    """

    with open(json_schema_path, "r") as schema_file:
        schema = json.load(schema_file)

    with open(scoring_matrix_path, "r") as matrix_file:
        scoring_matrix = json.load(matrix_file)

    jsonschema.validate(instance=scoring_matrix, schema=schema)

    for metric, details in scoring_matrix["metrics"].items():

        for i, r in enumerate(details["bands"]):
            if r["max"] is not None and r["min"] >= r["max"]:
                raise ValueError(f"{metric}: min must be < max")

            if i > 0:
                prev = details["bands"][i - 1]
                if prev["max"] != r["min"]:
                    raise ValueError(f"{metric}: ranges must be contiguous")

            if r["max"] is None and i != len(details["bands"]) - 1:
                raise ValueError(f"{metric}: open-ended range must be last")

    for i, r in enumerate(scoring_matrix["total_score_thresholds"]):
        if r["max"] is not None and r["min"] >= r["max"]:
            raise ValueError(f"Score category {r['label']}: min must be < max")

        if i > 0:
            prev = scoring_matrix["total_score_thresholds"][i - 1]
            if prev["max"] != r["min"]:
                raise ValueError(
                    f"Score category {r['label']}: ranges must be contiguous"
                )

        if r["max"] is None and i != len(scoring_matrix["total_score_thresholds"]) - 1:
            raise ValueError(
                f"Score category {r['label']}: open-ended range must be last"
            )

    return scoring_matrix


def score_record(record: dict, scoring_matrix: dict) -> int:
    total_score = 0

    for metric, details in scoring_matrix["metrics"].items():
        value = record.get(metric)
        if value is None:
            continue

        for band in details["bands"]:
            if band["max"] is None:
                if float(value) >= band["min"]:
                    total_score += band["score"]
                    break
            else:
                if band["min"] <= float(value) < band["max"]:
                    total_score += band["score"]
                    break

    return total_score


def total_score_category(record: dict, scoring_matrix: dict) -> str:
    score = score_record(record, scoring_matrix)

    thresholds = scoring_matrix["total_score_thresholds"]
    for category in thresholds:
        if category["max"] is None:
            if float(score) >= category["min"]:
                return category["label"]
        else:
            if category["min"] <= float(score) < category["max"]:
                return category["label"]


def run(args):

    bam_stats = generate_bam_stats(args.bam)
    reference_metadata = reference_metadata_parser(
        args.database_metadata, keep_accessions=bam_stats
    )

    ref_stat_rows = []

    for ref, depth_array in iter_depth_arrays(args.depth_tsv):
        if ref not in bam_stats:
            print(
                f"ERROR: Reference {ref} found in depth TSV but not in BAM stats.",
                file=sys.stderr,
            )
            sys.exit(1)

        stats = alignment_stats(depth_array, bam_stats[ref]["num_reads"])
        del depth_array
        stats["unique_accession"] = ref
        stats["taxon_id"] = reference_metadata[ref]["taxon_id"]
        stats["human_readable"] = reference_metadata[ref]["human_readable"]
        stats["accession_description"] = reference_metadata[ref]["accession_description"]
        stats["segment"] = reference_metadata[ref].get("segment", "")
        stats["sequence_length"] = reference_metadata[ref]["sequence_length"]
        stats["mean_read_identity"] = bam_stats[ref]["mean_identity"]
        stats["read_duplication_rate"] = bam_stats[ref]["duplication_rate"]
        stats["mean_alignment_length"] = bam_stats[ref]["mean_aln_length"]
        stats["forward_proportion"] = bam_stats[ref]["forward_proportion"]
        stats["uniquely_mapped_reads"] = bam_stats[ref]["uniquely_mapped_reads"]
        stats["mean_read_length"] = bam_stats[ref]["mean_read_length"]
        stats["mean_alignment_proportion"] = bam_stats[ref]["mean_alignment_proportion"]
        stats["mean_alignment_complexity"] = bam_stats[ref]["mean_alignment_complexity"]
        ref_stat_rows.append(stats)

    # Only expose the 'segment' column (added by newer database_metadata formats,
    # e.g. for multi-segment viral genomes) when at least one reference has a value.
    has_segment = any(row.get("segment") for row in ref_stat_rows)
    if not has_segment:
        for row in ref_stat_rows:
            row.pop("segment", None)
    segment_fieldname = ["segment"] if has_segment else []

    if not args.scoring_matrix:
        writer = csv.DictWriter(
            sys.stdout,
            delimiter="\t",
            fieldnames=[
                "taxon_id",
                "human_readable",
                "unique_accession",
                "accession_description",
                *segment_fieldname,
                "sequence_length",
                "evenness_value",
                "mean_depth",
                "coverage_1x",
                "coverage_10x",
                "mapped_reads",
                "uniquely_mapped_reads",
                "mapped_bases",
                "mean_read_identity",
                "read_duplication_rate",
                "forward_proportion",
                "mean_read_length",
                "mean_alignment_length",
                "mean_alignment_proportion",
                "mean_alignment_complexity",
            ],
        )
        writer.writeheader()
        writer.writerows(ref_stat_rows)
        return

    if args.json_schema:
        scoring_matrix = validate_scoring_matrix(args.scoring_matrix, args.json_schema)
    else:
        print(
            "WARNING: No JSON schema provided so skipping scoring matrix validation. This may break scoring!",
            file=sys.stderr,
        )
        scoring_matrix = json.load(open(args.scoring_matrix, "r"))

    writer = csv.DictWriter(
        sys.stdout,
        delimiter="\t",
        fieldnames=[
            "taxon_id",
            "human_readable",
            "unique_accession",
            "accession_description",
            *segment_fieldname,
            "sequence_length",
            "evenness_value",
            "mean_depth",
            "coverage_1x",
            "coverage_10x",
            "mapped_reads",
            "uniquely_mapped_reads",
            "mapped_bases",
            "mean_read_identity",
            "read_duplication_rate",
            "forward_proportion",
            "mean_read_length",
            "mean_alignment_length",
            "mean_alignment_proportion",
            "mean_alignment_complexity",
            "total_score",
            "confidence",
        ],
    )
    writer.writeheader()

    for row in ref_stat_rows:
        total_score = score_record(row, scoring_matrix)
        score_category = total_score_category(row, scoring_matrix)

        row["total_score"] = total_score
        row["confidence"] = score_category

    sorted_rows = sorted(
        ref_stat_rows,
        key=lambda x: x["total_score"],
        reverse=True,
    )

    writer.writerows(sorted_rows)


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Generate alignment report from depth TSV file."
    )
    parser.add_argument(
        "--depth_tsv",
        type=str,
        required=True,
        help="Path to the depth TSV file, generated by samtools depth -a.",
    )
    parser.add_argument(
        "--database_metadata",
        type=str,
        required=True,
        help="Path to the database metadata TSV file, containing reference taxonomy etc.",
    )
    parser.add_argument(
        "--scoring_matrix",
        type=str,
        help="Path to the scoring matrix file.",
    )
    parser.add_argument(
        "--json_schema",
        type=str,
        help="Path to the JSON schema file for validating the scoring matrix.",
    )

    parser.add_argument("bam", type=str, help="Path to the BAM file.")
    args = parser.parse_args()

    run(args)


if __name__ == "__main__":
    main()
