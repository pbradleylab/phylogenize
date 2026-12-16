#!/usr/bin/env python3
"""
Check the BH-adjusted q-values from the marine abundance analyses.

Supply --results-dir DIR containing <rank>/all-results.csv, or pass individual
--family-results, --order-results, --class-results, and --phylum-results files.
Use full results tables so BH correction includes every tested gene per taxon.
"""

import argparse
import csv
import math
import sys
from pathlib import Path


DEFAULT_RANKS=["family", "order", "class", "phylum"]
DEFAULT_GENES={"UniRef50_A0A3M5YQC6": "candidate of interest",
               "UniRef50_A0A4Q0PI99": "YagR",
               "UniRef50_A0A0F9DU02": "YagS",
               "UniRef50_A0A7W1HED1": "YagT",
               "UniRef50_A0A5B9WEQ8": "additional YagT"}
SUMMARY_FIELDS=["rank", "taxon", "status", "rows", "valid_p_values", "missing_p_values",
                "compared_q_values", "missing_reported_q", "mismatched_q_values",
                "max_abs_difference", "source_file"]
CANDIDATE_FIELDS=["rank", "taxon", "gene", "label", "status", "effect_size", "p_value",
                  "reported_q", "recomputed_bh_q", "abs_difference", "significant_bh",
                  "source_file"]


# Collect user input
def inparser():
	parser=argparse.ArgumentParser(description=__doc__,
	                              formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.add_argument("--results-dir", type=Path,
	                    help="Directory containing <rank>/all-results.csv")
	for rank in DEFAULT_RANKS:
		parser.add_argument("--"+rank+"-results", type=Path,
		                    help=f"{rank.capitalize()} full-results CSV; overrides --results-dir for this rank")
	parser.add_argument("--out-dir", type=Path,
	                    help="Default: RESULTS_DIR/bh-check, or ./bh-check for individual input files")
	parser.add_argument("--ranks", nargs="+",
	                    help="Ranks to check; defaults to all four with --results-dir, otherwise supplied files")
	parser.add_argument("--genes", nargs="+", default=list(DEFAULT_GENES))
	parser.add_argument("--tolerance", type=float, default=1e-10,
	                    help="Absolute q-value comparison tolerance (default: 1e-10)")
	parser.add_argument("--alpha", type=float, default=0.05,
	                    help="Significance threshold: q < alpha (default: 0.05)")
	args=parser.parse_args()
	if not math.isfinite(args.tolerance) or args.tolerance < 0:
		parser.error("--tolerance must be finite and nonnegative")
	if not 0 < args.alpha < 1:
		parser.error("--alpha must be between 0 and 1")
	if args.ranks is None:
		if args.results_dir is not None:
			args.ranks=DEFAULT_RANKS
		else:
			args.ranks=[rank for rank in DEFAULT_RANKS if getattr(args, rank+"_results") is not None]
	if not args.ranks:
		parser.error("Provide --results-dir or individual --family-results/--order-results/--class-results/--phylum-results files")
	for rank in args.ranks:
		if args.results_dir is None and getattr(args, rank+"_results", None) is None:
			parser.error(f"No input supplied for {rank}; provide --results-dir or --{rank}-results")
	return(args)


# Adjust the full set of p-values using BH, keeping the original row order
def adjust_bh(p_values):
	order=sorted(range(len(p_values)), key=lambda i: p_values[i])
	adjusted=[0.0] * len(p_values)
	rmin=1.0
	for position in range(len(order) - 1, -1, -1):
		index=order[position]
		rmin=min(rmin, p_values[index] * len(p_values) / (position + 1))
		adjusted[index]=rmin
	return(adjusted)


def probability(value, context):
	if value is None or value.strip().upper() in ["", "NA", "NAN"]:
		return(None)
	number=float(value)
	if not math.isfinite(number) or not 0 <= number <= 1:
		raise ValueError(f"{context}: expected a probability in [0, 1], got {value!r}")
	return(number)


# Read all genes and group the results by taxon
def read_results(path):
	groups={}
	with open(path, newline="", encoding="utf-8-sig") as handle:
		reader=csv.DictReader(handle)
		required={"taxon", "gene", "p.value", "q.value"}
		missing=required - set(reader.fieldnames or [])
		if missing:
			raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
		for line, row in enumerate(reader, start=2):
			if not row["taxon"] or not row["gene"]:
				raise ValueError(f"{path}:{line}: missing taxon or gene")
			row["p"]=probability(row["p.value"], f"{path}:{line}:p.value")
			row["q"]=probability(row["q.value"], f"{path}:{line}:q.value")
			groups.setdefault(row["taxon"], []).append(row)
	return(groups)


# Compare the saved q-values with BH correction across all genes in this taxon
def audit_taxon(rank, taxon, rows, path, genes, tolerance, alpha):
	valid=[row for row in rows if row["p"] is not None]
	for row, q_bh in zip(valid, adjust_bh([row["p"] for row in valid])):
		row["bh"]=q_bh
	compared=[row for row in valid if row["q"] is not None]
	differences=[abs(row["q"] - row["bh"]) for row in compared]
	mismatched=sum(difference > tolerance for difference in differences)
	missing_q=len(valid) - len(compared)
	status="pass" if valid and not (mismatched or missing_q) else "fail"
	summary={"rank": rank, "taxon": taxon, "status": status, "rows": len(rows),
	         "valid_p_values": len(valid), "missing_p_values": len(rows) - len(valid),
	         "compared_q_values": len(compared), "missing_reported_q": missing_q,
	         "mismatched_q_values": mismatched,
	         "max_abs_difference": max(differences) if differences else "NA",
	         "source_file": str(path)}

	# Select the candidate genes only after correcting the full set
	selected=[]
	for gene in genes:
		matches=[row for row in rows if row["gene"] == gene]
		if not matches:
			selected.append({"rank": rank, "taxon": taxon, "gene": gene,
			                 "label": DEFAULT_GENES.get(gene, ""),
			                 "status": "not_tested", "source_file": str(path)})
		for row in matches:
			q_bh=row.get("bh")
			difference=None
			if row["q"] is not None and q_bh is not None:
				difference=abs(row["q"] - q_bh)

			if q_bh is None:
				candidate_status="missing_p"
			elif difference is None:
				candidate_status="missing_reported_q"
			elif difference <= tolerance:
				candidate_status="match"
			else:
				candidate_status="mismatch"

			selected.append({"rank": rank, "taxon": taxon, "gene": gene,
			                 "label": DEFAULT_GENES.get(gene, ""), "status": candidate_status,
			                 "effect_size": row.get("effect.size", "NA"), "p_value": row["p"],
			                 "reported_q": row["q"], "recomputed_bh_q": q_bh,
			                 "abs_difference": difference,
			                 "significant_bh": q_bh < alpha if q_bh is not None else None,
			                 "source_file": str(path)})
	return(summary, selected)


# Put the candidate q-values and significance labels side by side for each rank
def make_rank_table(candidates, ranks, genes):
	columns=[]
	for rank in dict.fromkeys(ranks):
		taxa=list(dict.fromkeys(row.get("taxon", "") for row in candidates if row["rank"] == rank))
		if not taxa:
			taxa=[""]
		for taxon in taxa:
			# Keep separate columns if a rank contains more than one tested taxon
			name=rank if len(taxa) == 1 else f"{rank}_{taxon}"
			columns.append((rank, taxon, name))

	fields=["gene", "label"]
	for rank, taxon, name in columns:
		fields.extend([name+"_q", name+"_significance"])
	lookup={(row["rank"], row.get("taxon", ""), row["gene"]): row for row in candidates}
	table=[]
	for gene in genes:
		result={"gene": gene, "label": DEFAULT_GENES.get(gene, "")}
		for rank, taxon, name in columns:
			candidate=lookup.get((rank, taxon, gene), {})
			q_bh=candidate.get("recomputed_bh_q")
			result[name+"_q"]=q_bh
			if q_bh is None:
				result[name+"_significance"]=candidate.get("status", "not_tested")
			elif candidate["significant_bh"]:
				result[name+"_significance"]="significant"
			else:
				result[name+"_significance"]="not_significant"
		table.append(result)
	return(fields, table)


def write_tsv(path, fields, rows):
	with open(path, "w", newline="") as handle:
		writer=csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
		writer.writeheader()
		for row in rows:
			writer.writerow({key: "NA" if value is None else value for key, value in row.items()})


def main(args):
	summaries=[]
	candidates=[]
	checked=0
	failed=False
	for rank in args.ranks:
		path=getattr(args, rank+"_results", None)
		if path is None:
			path=args.results_dir / rank / "all-results.csv"
		print(f"{rank}: reading {path}")
		if not path.is_file():
			print(f"{rank}: MISSING {path}; skipped, no q-values verified", file=sys.stderr)
			summaries.append({"rank": rank, "status": "missing_input", "source_file": str(path)})
			for gene in args.genes:
				candidates.append({"rank": rank, "gene": gene,
				                   "label": DEFAULT_GENES.get(gene, ""),
				                   "status": "missing_input", "source_file": str(path)})
			continue

		groups=read_results(path)
		if not groups:
			summaries.append({"rank": rank, "status": "empty_input", "source_file": str(path)})
			failed=True
			print(f"{rank}: FAIL, input contains no data rows", file=sys.stderr)
		for taxon, rows in groups.items():
			summary, selected=audit_taxon(rank, taxon, rows, path, args.genes,
			                              args.tolerance, args.alpha)
			summaries.append(summary)
			candidates.extend(selected)
			checked=checked+1
			if summary["status"] != "pass":
				failed=True
			print(f"{rank}/{taxon}: {summary['status'].upper()}, "
			      f"{summary['valid_p_values']} valid p-values, "
			      f"{summary['mismatched_q_values']} q mismatches, "
			      f"{summary['missing_reported_q']} missing q-values, "
			      f"max difference={summary['max_abs_difference']}")

	# Write the full comparison summary and the candidate gene results
	out_dir=args.out_dir or (args.results_dir / "bh-check" if args.results_dir else Path("bh-check"))
	out_dir.mkdir(parents=True, exist_ok=True)
	write_tsv(out_dir / "summary.tsv", SUMMARY_FIELDS, summaries)
	write_tsv(out_dir / "candidate-q-values.tsv", CANDIDATE_FIELDS, candidates)
	fields, table=make_rank_table(candidates, args.ranks, args.genes)
	write_tsv(out_dir / "candidate-q-values-by-rank.tsv", fields, table)
	print(f"Checked {checked} taxon group(s). Reports: {out_dir}")
	# Missing ranks are reported but do not fail successfully checked ranks.
	return(1 if failed or checked == 0 else 0)


if __name__ == "__main__":
	args=inparser()
	sys.exit(main(args))
