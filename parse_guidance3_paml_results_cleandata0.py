#!/usr/bin/env python3
"""Summarize paired GUIDANCE3/PAML branch-site alternative/null CODEML outputs.

This is a newly reconstructed parser, not a byte-identical copy of the
historical September 2026 parser. Requires only Python's standard library.
It does not calculate p-values or BH-FDR (handled separately in Excel).
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path
from statistics import mean

LNL_RE = re.compile(r"lnL\(ntime:\s*\d+\s+np:\s*\d+\):\s*([-+]?\d+(?:\.\d*)?(?:[Ee][-+]?\d+)?)")
CTL_RE = re.compile(r"^\s*outfile\s*=\s*([^\s*#]+)", re.IGNORECASE | re.MULTILINE)
NUM_RE = re.compile(r"^OG(\d+)$")
COLUMNS = [
    "OMAGroup", "Gene_Symbol", "lnL_alt", "lnL_null", "LRT", "N_sequences",
    "Mean_original_length_aa", "Mean_after_GUIDANCE3_aa", "Mean_retained_percent",
    "Alignment_columns_original_aa", "Alignment_columns_after_GUIDANCE3_aa",
    "Alignment_columns_retained_percent", "cleandata", "Status"
]


def og_key(og: str) -> tuple[int, str]:
    m = NUM_RE.fullmatch(og)
    return (int(m.group(1)), og) if m else (10**12, og)


def load_mapping(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    if not path.is_file():
        raise ValueError(f"Gene mapping file not found: {path}")
    with path.open(encoding="utf-8-sig", newline="") as fh:
        first = fh.readline()
        delimiter = "\t" if "\t" in first else (";" if ";" in first else ",")
        fh.seek(0)
        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames or not {"OMAGroup", "Gene_Symbol"}.issubset(reader.fieldnames):
            raise ValueError("Gene map must contain OMAGroup and Gene_Symbol columns")
        mapping: dict[str, str] = {}
        for row in reader:
            og, gene = row["OMAGroup"].strip(), row["Gene_Symbol"].strip()
            if not og:
                continue
            if og in mapping and mapping[og] != gene:
                raise ValueError(f"Conflicting gene symbols for {og}")
            mapping[og] = gene
        return mapping


def ctl_output(run_dir: Path, og: str) -> Path:
    ctl_path = run_dir / "codeml.ctl"
    if not ctl_path.is_file():
        return run_dir / f"{og}.output"
    ctl = ctl_path.read_text(encoding="utf-8", errors="replace")
    match = CTL_RE.search(ctl)
    if match is None:
        return run_dir / f"{og}.output"
    out = Path(match.group(1).strip("'\""))
    if out.is_absolute() or ".." in out.parts:
        raise ValueError(f"Unsafe outfile path in {ctl_path}: {out}")
    return run_dir / out


def parse_lnl(run_dir: Path, og: str) -> tuple[float | None, str]:
    path = ctl_output(run_dir, og)
    if not path.is_file():
        return None, "OUTPUT_MISSING"
    text = path.read_text(encoding="utf-8", errors="replace")
    matches = LNL_RE.findall(text)
    if not matches:
        return None, "LNL_MISSING"
    # CODEML_RUN_OK is created only after the launcher validates completion.
    marker = run_dir / "CODEML_RUN_OK"
    return float(matches[-1]), ("OK" if marker.is_file() else "NOT_MARKED_COMPLETE")


def fasta_records(path: Path) -> list[str]:
    if not path.is_file():
        return []
    sequences: list[str] = []
    fragments: list[str] = []
    active = False
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if active:
                sequences.append("".join(fragments))
            active, fragments = True, []
        elif active:
            fragments.append(line)
        else:
            raise ValueError(f"Malformed FASTA: {path}")
    if active:
        sequences.append("".join(fragments))
    return sequences


def lengths(codon_root: Path | None, og: str) -> dict[str, int | float | str]:
    result: dict[str, int | float | str] = {k: "" for k in COLUMNS[5:12]}
    if codon_root is None:
        return result
    folder = codon_root / og
    full = fasta_records(folder / f"{og}_BestMSA_full_species.fasta")
    filtered = fasta_records(folder / f"{og}_BestMSA_filtered.fasta")
    if not full or not filtered:
        # Use the audited per-OG summary only for column lengths and sample size.
        summary = folder / "summary.json"
        if summary.is_file():
            d = json.loads(summary.read_text(encoding="utf-8"))
            for src, dst in [("n_sequences", "N_sequences"),
                             ("aa_columns_original", "Alignment_columns_original_aa"),
                             ("aa_columns_final", "Alignment_columns_after_GUIDANCE3_aa")]:
                result[dst] = d.get(src, "")
            before = result["Alignment_columns_original_aa"]
            after = result["Alignment_columns_after_GUIDANCE3_aa"]
            if isinstance(before, int) and before > 0 and isinstance(after, int):
                result["Alignment_columns_retained_percent"] = round(100 * after / before, 2)
        return result
    if len(full) != len(filtered):
        raise ValueError(f"Number of sequences differs between full and filtered FASTA for {og}")
    before_cols = len(full[0])
    after_cols = len(filtered[0])
    if before_cols <= 0 or len({len(s) for s in full}) != 1 or len({len(s) for s in filtered}) != 1:
        raise ValueError(f"Invalid alignment lengths for {og}")
    # Mean sequence lengths do not count alignment gaps.
    mean_before = mean(len(s.replace("-", "").replace(".", "")) for s in full)
    mean_after = mean(len(s.replace("-", "").replace(".", "")) for s in filtered)
    result.update({
        "N_sequences": len(full),
        "Mean_original_length_aa": round(mean_before, 3),
        "Mean_after_GUIDANCE3_aa": round(mean_after, 3),
        "Mean_retained_percent": round(100 * mean_after / mean_before, 2) if mean_before else "",
        "Alignment_columns_original_aa": before_cols,
        "Alignment_columns_after_GUIDANCE3_aa": after_cols,
        "Alignment_columns_retained_percent": round(100 * after_cols / before_cols, 2),
    })
    return result


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Extract 166 paired branch-site lnL and LRT into an Excel-friendly CSV")
    p.add_argument("--paml-root", required=True, type=Path, help="PAML_GUIDANCE3_cleandata0 folder")
    p.add_argument("--g3-root", type=Path, help="GUIDANCE3 project root containing codon_results/")
    p.add_argument("--codon-root", type=Path, help="Override codon_results folder")
    p.add_argument("--gene-map", type=Path, help="TSV/CSV with OMAGroup,Gene_Symbol")
    p.add_argument("--output", type=Path, help="Output CSV (default: PAML-root/PAML_cleandata0_lnl_lengths_EXCEL.csv)")
    p.add_argument("--sort", choices=["lrt", "og"], default="lrt", help="Descending LRT (default) or numeric OG")
    p.add_argument("--delimiter", choices=[";", ",", "tab"], default=";", help="CSV separator; default semicolon for Excel Spanish locale")
    p.add_argument("--expected-ogs", type=int, default=166)
    p.add_argument("--strict", action="store_true", help="Exit with error if model outputs are incomplete or count differs")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    root = args.paml_root.expanduser().resolve()
    alt_dir, null_dir = root / "alternative", root / "null"
    if not alt_dir.is_dir() or not null_dir.is_dir():
        raise SystemExit(f"ERROR: missing alternative/ or null/ in {root}")
    mapping = load_mapping(args.gene_map)
    codon_root = args.codon_root or (args.g3_root / "codon_results" if args.g3_root else root.parent / "codon_results")
    codon_root = codon_root.expanduser().resolve() if codon_root else None
    if codon_root is not None and not codon_root.is_dir():
        print(f"WARNING: codon alignments not found at {codon_root}; length columns will be blank", file=sys.stderr)
        codon_root = None
    og_alt = {x.name for x in alt_dir.iterdir() if x.is_dir() and NUM_RE.fullmatch(x.name)}
    og_null = {x.name for x in null_dir.iterdir() if x.is_dir() and NUM_RE.fullmatch(x.name)}
    if args.strict and (og_alt != og_null or len(og_alt) != args.expected_ogs):
        raise ValueError(f'Expected {args.expected_ogs} identical OG in both models; alternative={len(og_alt)}, null={len(og_null)}')
    if args.strict and args.gene_map and set(mapping) != og_alt:
        raise ValueError(f'Model OG do not match the study manifest: missing={sorted(set(mapping)-og_alt)}, unexpected={sorted(og_alt-set(mapping))}')
    ogs = sorted(og_alt | og_null, key=og_key)
    rows = []
    for og in ogs:
        a, astatus = parse_lnl(alt_dir / og, og)
        n, nstatus = parse_lnl(null_dir / og, og)
        lrt = max(0.0, 2 * (a-n)) if a is not None and n is not None else None
        status = "OK" if astatus == nstatus == "OK" else f"alternative:{astatus}|null:{nstatus}"
        r = {"OMAGroup": og, "Gene_Symbol": mapping.get(og, ""),
             "lnL_alt": a if a is not None else "", "lnL_null": n if n is not None else "",
             "LRT": round(lrt, 8) if lrt is not None else "", "cleandata": "", "Status": status}
        ctl = alt_dir / og / "codeml.ctl"
        if ctl.is_file():
            match = re.search(r"^\s*cleandata\s*=\s*([01])", ctl.read_text(encoding="utf-8"), re.MULTILINE)
            if match:
                r["cleandata"] = int(match.group(1))
        r.update(lengths(codon_root, og))
        rows.append(r)
    if args.sort == "lrt":
        rows.sort(key=lambda r: (r["LRT"] == "", -float(r["LRT"] or 0), og_key(r["OMAGroup"])))
    else:
        rows.sort(key=lambda r: og_key(r["OMAGroup"]))
    output = args.output or root / "PAML_cleandata0_lnl_lengths_EXCEL.csv"
    output = output.expanduser().resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    delimiter = "\t" if args.delimiter == "tab" else args.delimiter
    with output.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter=delimiter, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    ok_count = sum(r["Status"] == "OK" for r in rows)
    missing_genes = sum(not r["Gene_Symbol"] for r in rows)
    missing_lengths = sum(r["N_sequences"] == "" for r in rows)
    print(f"CSV: {output}")
    print(f"OGs: {len(rows)} (expected {args.expected_ogs}); complete pairs: {ok_count}; missing symbols: {missing_genes}; missing lengths: {missing_lengths}")
    problems = len(rows) != args.expected_ogs or ok_count != len(rows)
    if problems:
        print("WARNING: review Status column; do not assume all models completed", file=sys.stderr)
    return 1 if problems and args.strict else 0

if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError) as exc:
        raise SystemExit(f"ERROR: {exc}") from exc
