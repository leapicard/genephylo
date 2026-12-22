#!/usr/bin/env python3
"""
Select the sequences belonging to a gene of interest from a Treerecs
reconciled gene tree (NHX, from "-O nhx").

Each node of the NHX tree carries a duplication flag (D=Y or D=N). The gene tree
is walked from the root:
  - leaf         -> kept
  - speciation   -> all children kept (different species lineages)
  - duplication  -> the child holding the most seed sequences is kept. The other child
                    is kept too only if it is mostly made of seeds as well
                    (artefactual or in-paralog duplication); if it is mostly made
                    of other sequences, the duplication is the paralog split and
                    that child is dropped.

Sequence names are expected as SPECIES|GENE|ACCESSION. The seeds are the
sequences named after the gene of interest (field 2, case-insensitive). With
--hits, the gene of interest is the gene name of the best BLAST hit found in the
tree; when that hit has no gene name ('unknowngene'), it is the only seed.
Selected sequence names
are written one per line to <gene>_orthogroup_ids.txt; a summary of the
selection (counts and warnings useful for curation) is written to
<gene>_orthogroup.log.
"""

import argparse
import sys
from pathlib import Path

import newick


def is_duplication(node):
    return node.properties.get("D") == "Y"


def select(node, seeds, threshold, warnings):
    """Names of the leaves kept below `node`; `seeds` gives the number of seeds below each node."""
    if node.is_leaf:
        return [node.unquoted_name]
    children = node.descendants
    if is_duplication(node) and seeds[id(node)] > 0:
        best = max(children, key=lambda c: seeds[id(c)])
        kept = [best]
        for child in children:
            if child is best:
                continue
            n_seeds, n_leaves = seeds[id(child)], len(child.get_leaves())
            # keep the other side only if it is mostly made of the gene of interest
            if n_seeds / n_leaves > 1 - threshold:
                kept.append(child)
            elif n_seeds:
                warnings.append(f"{n_seeds} seed(s) placed in a paralogous clade ({n_seeds}/{n_leaves} seeds), dropped")
        children = kept
    elif is_duplication(node):
        warnings.append(
            "duplication without any seed below it, keeping both sides: "
            + ", ".join(leaf.unquoted_name for leaf in node.get_leaves())
        )
    return [name for child in children for name in select(child, seeds, threshold, warnings)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("nhx", type=Path, help="Treerecs output file (NHX)")
    seeds = parser.add_mutually_exclusive_group(required=True)
    seeds.add_argument("-g", "--gene", help="gene of interest: the seeds are the sequences named after it")
    seeds.add_argument("--hits", type=Path,
                       help="tabular BLAST results of the seed sequence, best hit first (sseqid in the first column, "
                            "as db|ACCESSION|): the gene of interest is the gene name of the best hit found in the tree")
    parser.add_argument("-p", "--prefix", help="prefix of the default output files (default: the gene of interest)")
    parser.add_argument("-s", "--sep", default="|", help="field separator in sequence names (default: '|')")
    parser.add_argument("-t", "--threshold", type=float, default=0.8,
                        help="at a duplication, the clade without the most seeds is dropped as paralogous "
                             "when at most 1 - THRESHOLD of its sequences are seeds (default: 0.8, "
                             "i.e. <= 20%% seeds); tolerates a few misannotated sequences")
    parser.add_argument("-o", "--output", type=Path,
                        help="file for the selected sequence names (default: <prefix>_orthogroup_ids.txt; '-' for stdout)")
    parser.add_argument("-l", "--log", type=Path,
                        help="log file for the selection summary (default: <prefix>_orthogroup.log)")
    args = parser.parse_args()

    # Treerecs writes a "> family ..." header line before each tree
    text = "\n".join(line for line in args.nhx.read_text().splitlines() if not line.startswith(">"))
    trees = newick.loads(text)
    leaves = [leaf.unquoted_name for tree in trees for leaf in tree.get_leaves()]

    def fields(name):
        return name.split(args.sep)

    best_hit, seed_names = None, None
    if args.hits:
        # accession of each hit, best first: the fields between the first and the last '|' of sseqid
        by_accession = {fields(n)[2]: n for n in leaves if len(fields(n)) >= 3}
        for line in args.hits.read_text().splitlines():
            sseqid = line.split("\t")[0].strip()
            parts = sseqid.split("|")
            accessions = parts[1:-1] if len(parts) > 2 else [sseqid]
            best_hit = next((by_accession[a] for a in accessions if a in by_accession), None)
            if best_hit:
                break
        gene = fields(best_hit)[1] if best_hit else None
        if gene is not None and gene.lower() == "unknowngene":
            seed_names = {best_hit}
    else:
        gene = args.gene

    prefix = args.prefix or gene or "unknown"
    log_path = args.log or Path(f"{prefix}_orthogroup.log")
    output_path = args.output or Path(f"{prefix}_orthogroup_ids.txt")
    log = open(log_path, "w")

    def fail(message):
        print(f"ERROR: {message}", file=log)
        log.close()
        sys.exit(f"ERROR: {message}")

    print(f"input: {args.nhx}", file=log)
    print(f"output: {output_path}", file=log)
    if args.hits:
        print(f"BLAST hits: {args.hits}", file=log)
        if best_hit is None:
            fail(f"none of the BLAST hits in {args.hits} is in {args.nhx}")
        print(f"best BLAST hit in the tree: {best_hit}", file=log)
    print(f"gene: {gene}" + (" (no gene name: the best hit is the only seed)" if seed_names else ""), file=log)
    print(f"separator: {args.sep}", file=log)
    print(f"threshold: {args.threshold}", file=log)

    def is_seed(name):
        if seed_names is not None:
            return name in seed_names
        f = fields(name)
        return len(f) >= 3 and f[1].lower() == gene.lower()

    if not trees:
        fail(f"no tree found in {args.nhx}")

    selected, all_leaves, n_seeds, warnings = [], [], 0, []
    for tree in trees:
        seeds = {}
        for node in tree.walk(mode="postorder"):
            seeds[id(node)] = int(is_seed(node.unquoted_name)) if node.is_leaf else sum(seeds[id(c)] for c in node.descendants)
        all_leaves += [leaf.unquoted_name for leaf in tree.get_leaves()]
        n_seeds += seeds[id(tree)]
        if seeds[id(tree)]:
            selected += select(tree, seeds, args.threshold, warnings)

    if n_seeds == 0:
        fail(f"no sequence named '{gene}' (field 2, case-insensitive) in {args.nhx}")

    selected_set = set(selected)
    seeds_out = [n for n in all_leaves if is_seed(n) and n not in selected_set]
    others_in = [n for n in selected if not is_seed(n)]

    to_stdout = str(output_path) == "-"
    out = sys.stdout if to_stdout else open(output_path, "w")
    for name in selected:
        print(name, file=out)
    if not to_stdout:
        out.close()

    print(f"leaves in tree: {len(all_leaves)}", file=log)
    print(f"seed sequences ({gene}): {n_seeds}", file=log)
    print(f"selected sequences: {len(selected)}", file=log)
    if seeds_out:
        print(f"WARNING: {len(seeds_out)} seed(s) not selected: " + ", ".join(seeds_out), file=log)
    if others_in:
        print(f"NOTE: {len(others_in)} selected sequence(s) with another gene name: " + ", ".join(others_in), file=log)
    for w in warnings:
        print(f"WARNING: {w}", file=log)
    log.close()


if __name__ == "__main__":
    main()
