#!/usr/bin/env python3
"""
Handle the sequences of species that are not in the species tree.

Treerecs stops when a gene tree leaf has no species in the species tree. Sequence
names are expected as SPECIES|GENE|ACCESSION, the species tree leaves being the
species codes.

  prune        Remove the leaves of absent species from the gene tree, so that
               Treerecs can reconcile it. Branch lengths are summed and the
               support of the remaining branch is kept where a node is removed.

  reintegrate  Add back to the orthogroup the sequences of absent species that
               the full gene tree places within it. The tree is unrooted, so each
               absent sequence is placed in the tree of the present sequences
               (other absent sequences left out): the groups of sequences around
               its branch are looked at. It is added when at least two of these
               groups hold orthogroup sequences and at most one holds sequences
               outside the orthogroup: wherever the tree is rooted outside the
               orthogroup, its sister group is then made of orthogroup sequences
               only. A sequence on the branch between the orthogroup and the other
               sequences is not added, as it may be a paralog as well as an
               ortholog from an outgroup species.

Trees are read and written with the newick library.
"""

import argparse
import sys
from pathlib import Path

import newick


def read_tree(path):
    return newick.read(path)[0]


def leaf_names(tree):
    return [leaf.unquoted_name for leaf in tree.get_leaves()]


def species_of(name, sep):
    return name.split(sep)[0]


def read_species(path):
    return {name for name in leaf_names(read_tree(path)) if name}


def prune(tree, absent):
    """Remove the leaves in `absent`, then the nodes left with no child or a single child.

    Branch lengths are summed and the support of the remaining branch is kept where a node is removed.
    """
    tree.prune([leaf for leaf in tree.get_leaves() if leaf.unquoted_name not in absent], inverse=True)
    tree.remove_redundant_nodes(preserve_lengths=True)
    tree.length = None
    return tree


def placement(tree_path, absent, seq):
    """Leaf names of the groups around the branch of `seq`, in the tree of the present sequences and `seq`."""
    root = prune(read_tree(tree_path), absent - {seq})
    leaf = next(leaf for leaf in root.get_leaves() if leaf.unquoted_name == seq)
    # unrooted view: neighbours of each node, then step over the nodes left with two neighbours
    def neighbours(node):
        out = list(node.descendants)
        if node.ancestor is not None:
            out.append(node.ancestor)
        return out
    previous, node = leaf, leaf.ancestor if leaf.ancestor is not None else leaf.descendants[0]
    while len(neighbours(node)) == 2:
        nxt = next(n for n in neighbours(node) if n is not previous)
        previous, node = node, nxt
    groups = []
    for start in neighbours(node):
        if start is previous:
            continue
        names, stack, seen = [], [start], {id(node)}
        while stack:
            current = stack.pop()
            seen.add(id(current))
            if current.is_leaf:
                names.append(current.unquoted_name)
            stack.extend(n for n in neighbours(current) if id(n) not in seen)
        groups.append(names)
    return groups


def cmd_prune(args):
    species = read_species(args.species_tree)
    tree = read_tree(args.tree)
    names = leaf_names(tree)
    absent = {name for name in names if species_of(name, args.sep) not in species}
    with open(args.log, "w") as log:
        print(f"input: {args.tree}", file=log)
        print(f"species tree: {args.species_tree}", file=log)
        print(f"leaves in gene tree: {len(names)}", file=log)
        print(f"leaves removed (species not in the species tree): {len(absent)}", file=log)
        codes = sorted({species_of(name, args.sep) for name in absent})
        if codes:
            print("species not in the species tree: " + ", ".join(codes), file=log)
        for name in names:
            if name in absent:
                print(f"removed: {name}", file=log)
        if len(names) - len(absent) < 2:
            message = "fewer than 2 sequences are left once the species not in the species tree are removed"
            print(f"ERROR: {message}", file=log)
            sys.exit(f"ERROR: {message}")
    newick.write(prune(tree, absent), args.output)


def cmd_reintegrate(args):
    species = read_species(args.species_tree)
    names = leaf_names(read_tree(args.tree))
    absent = {name for name in names if species_of(name, args.sep) not in species}
    orthogroup = [line.strip() for line in Path(args.ids).read_text().splitlines() if line.strip()]
    in_orthogroup = set(orthogroup)
    present = [name for name in names if name not in absent]

    added, log_lines = [], []
    for seq in [name for name in names if name in absent]:
        if len(present) < 2:
            log_lines.append(f"not added: {seq} (fewer than 2 sequences of species in the species tree)")
            continue
        groups = placement(args.tree, absent, seq)
        with_orthogroup = [g for g in groups if any(n in in_orthogroup for n in g)]
        with_others = [g for g in groups if any(n not in in_orthogroup for n in g)]
        others = sorted({n for g in with_others for n in g if n not in in_orthogroup})
        if len(with_orthogroup) >= 2 and len(with_others) <= 1:
            added.append(seq)
            log_lines.append(f"added: {seq}")
        elif not with_orthogroup:
            log_lines.append(f"not added: {seq} (away from the orthogroup)")
        elif len(with_others) >= 2:
            shown = ", ".join(others[:5]) + (", ..." if len(others) > 5 else "")
            log_lines.append(f"not added: {seq} (next to sequences outside the orthogroup: {shown})")
        else:
            # one group of orthogroup sequences only, one of other sequences only
            log_lines.append(f"not added: {seq} (on the branch between the orthogroup and other sequences: ortholog or paralog)")

    with open(args.output, "w") as out:
        for name in orthogroup + added:
            print(name, file=out)
    with open(args.log, "w") as log:
        print(f"input tree: {args.tree}", file=log)
        print(f"orthogroup ids: {args.ids}", file=log)
        print(f"species tree: {args.species_tree}", file=log)
        print(f"orthogroup sequences: {len(orthogroup)}", file=log)
        print(f"sequences of species not in the species tree: {len(absent)}", file=log)
        print(f"added to the orthogroup: {len(added)}", file=log)
        for line in log_lines:
            print(line, file=log)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--tree", required=True, type=Path, help="gene tree with every sequence (Newick)")
    common.add_argument("--species-tree", required=True, type=Path, help="species tree, with leaves named by species code (Newick)")
    common.add_argument("--sep", default="|", help="field separator in sequence names (default: '|')")
    common.add_argument("--output", required=True, type=Path)
    common.add_argument("--log", required=True, type=Path)
    p = sub.add_parser("prune", parents=[common], help="remove the leaves of absent species from the gene tree")
    p.set_defaults(func=cmd_prune)
    r = sub.add_parser("reintegrate", parents=[common], help="add back absent-species sequences placed within the orthogroup")
    r.add_argument("--ids", required=True, type=Path, help="orthogroup sequence names, one per line")
    r.set_defaults(func=cmd_reintegrate)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
