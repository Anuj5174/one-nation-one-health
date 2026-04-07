#!/usr/bin/env python3
"""
T-Cell Receptor Specificity Predictor - Project One Health
==========================================================
Predicts T-Cell Receptor specificity based on sequence similarity
to known reference receptors.

Usage:
  python tcrmatch.py -i <input_file> -t <num_threads> [-s <threshold>]
                     [-d <database>] [-a] [-k] [-m <MAX_RAM_GB>]
"""

import argparse
import sys
import math
import csv
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from typing import Dict, List, Tuple, Optional

# ---------------------------------------------------------------------------
# Constants & version
# ---------------------------------------------------------------------------
VERSION = "1.3-py"
ALPHABET = "ARNDCQEGHILKMFPSTWYV"
P_KMIN   = 1
P_KMAX   = 30
P_BETA   = 0.11387

# ---------------------------------------------------------------------------
# BLOSUM-derived joint probability matrix (20×20)
# ---------------------------------------------------------------------------
BLM_QIJ = [
    [0.0215,0.0023,0.0019,0.0022,0.0016,0.0019,0.003, 0.0058,0.0011,0.0032,0.0044,0.0033,0.0013,0.0016,0.0022,0.0063,0.0037,0.0004,0.0013,0.0051],
    [0.0023,0.0178,0.002, 0.0016,0.0004,0.0025,0.0027,0.0017,0.0012,0.0012,0.0024,0.0062,0.0008,0.0009,0.001, 0.0023,0.0018,0.0003,0.0009,0.0016],
    [0.0019,0.002, 0.0141,0.0037,0.0004,0.0015,0.0022,0.0029,0.0014,0.001, 0.0014,0.0024,0.0005,0.0008,0.0009,0.0031,0.0022,0.0002,0.0007,0.0012],
    [0.0022,0.0016,0.0037,0.0213,0.0004,0.0016,0.0049,0.0025,0.001, 0.0012,0.0015,0.0024,0.0005,0.0008,0.0012,0.0028,0.0019,0.0002,0.0006,0.0013],
    [0.0016,0.0004,0.0004,0.0004,0.0119,0.0003,0.0004,0.0008,0.0002,0.0011,0.0016,0.0005,0.0004,0.0005,0.0004,0.001, 0.0009,0.0001,0.0003,0.0014],
    [0.0019,0.0025,0.0015,0.0016,0.0003,0.0073,0.0035,0.0014,0.001, 0.0009,0.0016,0.0031,0.0007,0.0005,0.0008,0.0019,0.0014,0.0002,0.0007,0.0012],
    [0.003, 0.0027,0.0022,0.0049,0.0004,0.0035,0.0161,0.0019,0.0014,0.0012,0.002, 0.0041,0.0007,0.0009,0.0014,0.003, 0.002, 0.0003,0.0009,0.0017],
    [0.0058,0.0017,0.0029,0.0025,0.0008,0.0014,0.0019,0.0378,0.001, 0.0014,0.0021,0.0025,0.0007,0.0012,0.0014,0.0038,0.0022,0.0004,0.0008,0.0018],
    [0.0011,0.0012,0.0014,0.001, 0.0002,0.001, 0.0014,0.001, 0.0093,0.0006,0.001, 0.0012,0.0004,0.0008,0.0005,0.0011,0.0007,0.0002,0.0015,0.0006],
    [0.0032,0.0012,0.001, 0.0012,0.0011,0.0009,0.0012,0.0014,0.0006,0.0184,0.0114,0.0016,0.0025,0.003, 0.001, 0.0017,0.0027,0.0004,0.0014,0.012 ],
    [0.0044,0.0024,0.0014,0.0015,0.0016,0.0016,0.002, 0.0021,0.001, 0.0114,0.0371,0.0025,0.0049,0.0054,0.0014,0.0024,0.0033,0.0007,0.0022,0.0095],
    [0.0033,0.0062,0.0024,0.0024,0.0005,0.0031,0.0041,0.0025,0.0012,0.0016,0.0025,0.0161,0.0009,0.0009,0.0016,0.0031,0.0023,0.0003,0.001, 0.0019],
    [0.0013,0.0008,0.0005,0.0005,0.0004,0.0007,0.0007,0.0007,0.0004,0.0025,0.0049,0.0009,0.004, 0.0012,0.0004,0.0009,0.001, 0.0002,0.0006,0.0023],
    [0.0016,0.0009,0.0008,0.0008,0.0005,0.0005,0.0009,0.0012,0.0008,0.003, 0.0054,0.0009,0.0012,0.0183,0.0005,0.0012,0.0012,0.0008,0.0042,0.0026],
    [0.0022,0.001, 0.0009,0.0012,0.0004,0.0008,0.0014,0.0014,0.0005,0.001, 0.0014,0.0016,0.0004,0.0005,0.0191,0.0017,0.0014,0.0001,0.0005,0.0012],
    [0.0063,0.0023,0.0031,0.0028,0.001, 0.0019,0.003, 0.0038,0.0011,0.0017,0.0024,0.0031,0.0009,0.0012,0.0017,0.0126,0.0047,0.0003,0.001, 0.0024],
    [0.0037,0.0018,0.0022,0.0019,0.0009,0.0014,0.002, 0.0022,0.0007,0.0027,0.0033,0.0023,0.001, 0.0012,0.0014,0.0047,0.0125,0.0003,0.0009,0.0036],
    [0.0004,0.0003,0.0002,0.0002,0.0001,0.0002,0.0003,0.0004,0.0002,0.0004,0.0007,0.0003,0.0002,0.0008,0.0001,0.0003,0.0003,0.0065,0.0009,0.0004],
    [0.0013,0.0009,0.0007,0.0006,0.0003,0.0007,0.0009,0.0008,0.0015,0.0014,0.0022,0.001, 0.0006,0.0042,0.0005,0.001, 0.0009,0.0009,0.0102,0.0015],
    [0.0051,0.0016,0.0012,0.0013,0.0014,0.0012,0.0017,0.0018,0.0006,0.012, 0.0095,0.0019,0.0023,0.0026,0.0012,0.0024,0.0036,0.0004,0.0015,0.0196],
]

# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------
@dataclass
class Peptide:
    seq: str
    length: int
    aff: float = -99.9
    indices: List[int] = field(default_factory=list)   # alphabet index per residue


@dataclass
class ReferenceDataRow:
    amino_acid_sequence: str
    original_sequence: str
    receptor_group: str
    epitope: str
    organism: str
    antigen: str


# ---------------------------------------------------------------------------
# K1 matrix computation (precomputed once at startup)
# ---------------------------------------------------------------------------
def compute_k1_matrix() -> List[List[float]]:
    """Compute the K1 kernel matrix from BLM_QIJ."""
    marg = [sum(BLM_QIJ[j]) for j in range(20)]
    k1 = [[0.0] * 20 for _ in range(20)]
    for j in range(20):
        for k in range(20):
            val = BLM_QIJ[j][k] / (marg[j] * marg[k])
            k1[j][k] = val ** P_BETA
    return k1

K1 = compute_k1_matrix()   # global, computed once


# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------
def trim(seq: str) -> str:
    """Remove flanking C and F/W residues (standard convention)."""
    if len(seq) >= 2 and seq[0] == 'C' and seq[-1] in ('F', 'W'):
        return seq[1:-1]
    return seq


def is_valid_sequence(seq: str) -> bool:
    """Return True if every character is a valid amino acid."""
    return all(c in ALPHABET for c in seq)


def get_nth_field(line: str, n: int) -> str:
    """Return the n-th whitespace-delimited field (0-indexed)."""
    parts = line.split()
    return parts[n] if n < len(parts) else ""


# ---------------------------------------------------------------------------
# k3 kernel calculation
# ---------------------------------------------------------------------------
def k3_sum(pep1: Peptide, pep2: Peptide) -> float:
    """
    Compute the K3 string kernel between two peptides.
    Mirrors the C++ k3_sum() function exactly.
    """
    k3 = 0.0
    # k2_prod_save[k][start1][start2]
    k2_save: Dict[Tuple[int,int,int], float] = {}

    for k in range(P_KMIN, P_KMAX + 1):
        for s1 in range(pep1.length - k + 1):
            for s2 in range(pep2.length - k + 1):
                j1 = pep1.indices[s1 + k - 1]
                j2 = pep2.indices[s2 + k - 1]
                term = K1[j1][j2]

                if k == 1:
                    k2 = term
                else:
                    k2 = k2_save.get((k - 1, s1, s2), 0.0) * term

                k2_save[(k, s1, s2)] = k2
                k3 += k2

    return k3


# ---------------------------------------------------------------------------
# File reading functions
# ---------------------------------------------------------------------------
def read_ref_data(ref_file: str) -> List[str]:
    """Read trimmed CDR3b sequences from the reference TSV file (first column)."""
    sequences: List[str] = []
    try:
        with open(ref_file, newline='', encoding='utf-8') as fh:
            for line in fh:
                cols = line.split('\t')
                seq = cols[0].strip()
                if seq and seq != "trimmed_seq":
                    sequences.append(seq)
    except FileNotFoundError:
        pass
    return sequences


def create_ref_map(ref_file: str) -> Dict[str, List[ReferenceDataRow]]:
    """Build a dict mapping trimmed_seq → list of ReferenceDataRow."""
    ref_map: Dict[str, List[ReferenceDataRow]] = {}
    try:
        with open(ref_file, newline='', encoding='utf-8') as fh:
            reader = csv.reader(fh, delimiter='\t')
            for row in reader:
                # Pad row to 6 columns
                while len(row) < 6:
                    row.append('')
                key = row[0]
                entry = ReferenceDataRow(
                    amino_acid_sequence=row[0],
                    original_sequence=row[1],
                    receptor_group=row[2],
                    epitope=row[3],
                    organism=row[4],
                    antigen=row[5],
                )
                ref_map.setdefault(key, []).append(entry)
    except FileNotFoundError:
        pass
    return ref_map


def read_airr_data(airr_file: str) -> Optional[List[str]]:
    """
    Read CDR3 amino-acid sequences from an AIRR TSV file.
    Looks for the 'cdr3_aa' column in the header.
    Returns None on error.
    """
    try:
        with open(airr_file, newline='', encoding='utf-8') as fh:
            reader = csv.reader(fh, delimiter='\t')
            header = next(reader, None)
            if header is None:
                print("ERROR: AIRR file is empty.", file=sys.stderr)
                return None
            try:
                col = header.index('cdr3_aa')
            except ValueError:
                print("Cannot find cdr3_aa column in AIRR TSV input file", file=sys.stderr)
                return None
            sequences = []
            for row in reader:
                if col < len(row):
                    sequences.append(row[col])
            return sequences
    except FileNotFoundError:
        print(f"ERROR: File not found: {airr_file}", file=sys.stderr)
        return None


def read_trust4_data(trust4_file: str) -> Tuple[Optional[str], List[Tuple[str, str]]]:
    """
    Read a TRUST4-formatted file.
    Returns (header_line, list of (original_line, cdr3aa_sequence)).
    """
    VALID_HEADER = "#count\tfrequency\tCDR3nt\tCDR3aa\tV\tD\tJ\tC\tcid\tcid_full_length"
    results: List[Tuple[str, str]] = []
    try:
        with open(trust4_file, encoding='utf-8') as fh:
            header = fh.readline().rstrip('\r\n')
            if header != VALID_HEADER:
                print("ERROR: Invalid TRUST4 header. Please check input file format.", file=sys.stderr)
                print(f"Input file: {trust4_file}", file=sys.stderr)
                return None, []
            for line in fh:
                line = line.rstrip('\r\n')
                if _is_tcr_gene(line):
                    parts = line.split('\t')
                    if len(parts) > 3:
                        results.append((line, parts[3]))
        return header, results
    except FileNotFoundError:
        print(f"ERROR: File not found: {trust4_file}", file=sys.stderr)
        return None, []


def _is_tcr_gene(line: str) -> bool:
    """Check if VDJ fields in the TRUST4 line contain a TRB gene."""
    parts = line.split('\t')
    for i in (4, 5, 6):
        if i < len(parts) and parts[i].startswith("TRB"):
            return True
    return False


# ---------------------------------------------------------------------------
# Peptide list builders
# ---------------------------------------------------------------------------
def build_peplist(sequences: List[str], do_trim: bool) -> List[Peptide]:
    """Convert a list of raw sequences into Peptide objects (with trimming)."""
    peplist: List[Peptide] = []
    for seq in sequences:
        seq = seq.strip()
        if not seq:
            continue
        invalid = False
        for i, c in enumerate(seq):
            if c not in ALPHABET:
                print(f"Invalid amino acid found in '{seq}' at position {i+1}. Skipping.", file=sys.stderr)
                invalid = True
                break
        if invalid:
            continue
        if do_trim:
            seq = trim(seq)
        peplist.append(Peptide(seq=seq, length=len(seq)))
    return peplist


# ---------------------------------------------------------------------------
# Self-similarity normalization (aff computation)
# ---------------------------------------------------------------------------
def compute_affinities(peplist: List[Peptide]) -> None:
    """
    Fill in pep.indices and pep.aff (self-kernel, k3 vs itself) for every peptide.
    Done in-place. Parallelised with threads.
    """
    def _process(pep: Peptide) -> None:
        pep.indices = [ALPHABET.index(c) for c in pep.seq]
        pep.aff = k3_sum(pep, pep)

    # Use threads — Python GIL is released by math-heavy code indirectly,
    # but more importantly this mirrors the C++ omp parallel for structure.
    with ThreadPoolExecutor() as executor:
        list(executor.map(_process, peplist))


# ---------------------------------------------------------------------------
# Match finding
# ---------------------------------------------------------------------------
def find_matches(
    peplist1: List[Peptide],
    peplist2: List[Peptide],
    threshold: float,
    memory_limit_bytes: int,
) -> List[Tuple[str, str, float, int]]:
    """
    Compare every peptide in peplist1 against every peptide in peplist2.
    Returns list of (seq1, seq2, score, input_index) tuples above threshold.
    Parallelised per peplist1 entry.
    """
    results: List[Tuple[str, str, float, int]] = []
    current_mem = 0
    # Approx bytes per result tuple (4 fields)
    ITEM_SIZE = 200  # conservative estimate

    exceeded = False

    def _compare_one(i: int) -> List[Tuple[str, str, float, int]]:
        pep1 = peplist1[i]
        local: List[Tuple[str, str, float, int]] = []
        for j, pep2 in enumerate(peplist2):
            score = k3_sum(pep1, pep2) / math.sqrt(pep1.aff * pep2.aff)
            if score > threshold:
                local.append((pep1.seq, pep2.seq, score, i))
        return local

    with ThreadPoolExecutor() as executor:
        futures = {executor.submit(_compare_one, i): i for i in range(len(peplist1))}
        for future in as_completed(futures):
            if exceeded:
                future.cancel()
                continue
            batch = future.result()
            results.extend(batch)
            current_mem += len(batch) * ITEM_SIZE
            if current_mem > memory_limit_bytes:
                exceeded = True
                limit_gb = memory_limit_bytes // (1024**3)
                print(f"{len(results)} matches processed so far. TCRMatch exceeded the {limit_gb}GB limit for RAM usage.", file=sys.stderr)
                print("Consider partitioning your input or increasing the memory limit using the -m flag.", file=sys.stderr)
                print("Aborting.", file=sys.stderr)

    # Deduplicate
    seen = set()
    unique: List[Tuple[str, str, float, int]] = []
    for item in results:
        if item not in seen:
            seen.add(item)
            unique.append(item)
    return unique


# ---------------------------------------------------------------------------
# Output formatting
# ---------------------------------------------------------------------------
def format_output(
    matches: List[Tuple[str, str, float, int]],
    ref_map: Dict[str, List[ReferenceDataRow]],
) -> List[str]:
    """Convert raw match tuples to formatted TSV output lines."""
    lines: List[str] = []
    for (seq1, seq2, score, _) in matches:
        rows = ref_map.get(seq2, [])
        for row in rows:
            line = (
                f"{seq1}\t{seq2}\t{score:.6f}\t"
                f"{row.receptor_group}\t{row.epitope}\t"
                f"{row.antigen}\t{row.organism}\n"
            )
            lines.append(line)
    return lines


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser(
        prog="tcrmatch",
        description="TCRMatch — predict TCR specificity via CDR3β sequence similarity (Python port)",
    )
    parser.add_argument("-i", required=True, metavar="INPUT_FILE",
                        help="Path to input file (newline-separated CDR3β sequences or AIRR TSV)")
    parser.add_argument("-t", required=True, type=int, metavar="NUM_THREADS",
                        help="Number of threads (≥ 1). Python uses a thread pool.")
    parser.add_argument("-s", type=float, default=0.97, metavar="THRESHOLD",
                        help="Similarity threshold (default: 0.97)")
    parser.add_argument("-d", default=os.path.join("database", "main_db.tsv"),
                        metavar="DATABASE",
                        help="Path to database TSV (default: database/main_db.tsv)")
    parser.add_argument("-a", action="store_true",
                        help="Input file is in AIRR TSV format")
    parser.add_argument("-k", action="store_true",
                        help="Disable flanking residue trimming")
    parser.add_argument("-r", action="store_true",
                        help="Input file is in TRUST4 format")
    parser.add_argument("-m", type=float, default=2.0, metavar="MAX_RAM_GB",
                        help="Maximum RAM usage in GB (default: 2)")
    parser.add_argument("-v", action="store_true",
                        help="Print version and exit")

    args = parser.parse_args()

    if args.v:
        print(VERSION)
        return 0

    # Validate
    if args.t < 1:
        print("Number of threads cannot be less than one.", file=sys.stderr)
        return 1
    if not (0.0 <= args.s <= 1.0):
        print("Threshold must be between 0 and 1.", file=sys.stderr)
        return 1

    threshold    = args.s
    do_trim      = not args.k
    memory_limit = int(args.m * 1024 * 1024 * 1024)

    # ---- Read reference database ----
    print(f"[INFO] Loading database: {args.d}", file=sys.stderr)
    ref_map  = create_ref_map(args.d)
    ref_seqs = read_ref_data(args.d)
    if not ref_seqs:
        print("Failed to read database file — please specify the correct path to the database.", file=sys.stderr)
        return 1

    # ---- Parse input file ----
    trust4_header: Optional[str] = None
    trust4_inputlines: List[str] = []
    raw_sequences: List[str] = []

    if args.a:
        # AIRR TSV format
        data = read_airr_data(args.i)
        if data is None:
            return 1
        raw_sequences = data
        do_trim = False   # no trimming for AIRR (matches C++ behaviour)

    elif args.r:
        # TRUST4 format
        trust4_header, pairs = read_trust4_data(args.i)
        if trust4_header is None:
            return 1
        for orig_line, cdr3aa in pairs:
            trust4_inputlines.append(orig_line)
            raw_sequences.append(cdr3aa)

    else:
        # Plain text, one sequence per line
        try:
            with open(args.i, encoding='utf-8') as fh:
                raw_sequences = [ln.rstrip('\r\n') for ln in fh if ln.strip()]
        except FileNotFoundError:
            print(f"ERROR: Input file not found: {args.i}", file=sys.stderr)
            return 1

    # ---- Build peptide lists ----
    print("[INFO] Building input peptide list …", file=sys.stderr)
    peplist1 = build_peplist(raw_sequences, do_trim)
    if not peplist1:
        print("ERROR: No valid sequences in input file.", file=sys.stderr)
        return 1

    print("[INFO] Building database peptide list …", file=sys.stderr)
    # Database sequences are already trimmed in the TSV; never re-trim
    peplist2: List[Peptide] = []
    for seq in ref_seqs:
        if all(c in ALPHABET for c in seq):
            peplist2.append(Peptide(seq=seq, length=len(seq)))
        else:
            print(f"Invalid amino acid in database sequence '{seq}'. Skipping.", file=sys.stderr)

    # ---- Compute self-affinities ----
    print("[INFO] Computing self-affinities …", file=sys.stderr)
    compute_affinities(peplist1)
    compute_affinities(peplist2)

    # ---- Find matches ----
    print(f"[INFO] Searching {len(peplist1)} inputs vs {len(peplist2)} database entries (threshold={threshold}) …", file=sys.stderr)
    matches = find_matches(peplist1, peplist2, threshold, memory_limit)

    # ---- Format and print output ----
    was_trimmed = "trimmed_" if do_trim else ""
    header = f"{was_trimmed}input_sequence\tmatch_sequence\tscore\treceptor_group\tepitope\tantigen\torganism"

    output_lines = format_output(matches, ref_map)

    if args.r and trust4_header:
        # TRUST4 mode: prepend TRUST4 columns
        print(trust4_header + "\t" + header)
        for orig_line in trust4_inputlines:
            orig_seq = get_nth_field(orig_line, 3)
            trimmed_orig = trim(orig_seq) if do_trim else orig_seq
            for out_line in output_lines:
                tcrmatch_seq = out_line.split('\t')[0]
                if trimmed_orig == tcrmatch_seq:
                    print(orig_line + "\t" + out_line, end='')
    else:
        print(header)
        for line in output_lines:
            print(line, end='')

    return 0


if __name__ == "__main__":
    sys.exit(main())
