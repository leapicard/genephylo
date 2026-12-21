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

Only the Python standard library is used.
"""

import argparse
import sys
from pathlib import Path


class Node:
    def __init__(self, name="", length=None):
        self.name = name        # leaf name, or support label of an internal node
        self.length = length    # branch length to the parent, as written in the file
        self.children = []
        self.parent = None

    def is_leaf(self):
        return not self.children

    def add(self, child):
        child.parent = self
        self.children.append(child)

    def leaves(self):
        if self.is_leaf():
            return [self]
        return [leaf for child in self.children for leaf in child.leaves()]


def parse_newick(text):
    """Parse a Newick tree: names may be quoted, [comments] are skipped."""
    text = text.strip()
    pos = 0

    def skip():
        nonlocal pos
        while pos < len(text):
            if text[pos].isspace():
                pos += 1
            elif text[pos] == "[":
                end = text.find("]", pos)
                if end < 0:
                    raise ValueError("unclosed comment in Newick tree")
                pos = end + 1
            else:
                break

    def label():
        nonlocal pos
        skip()
        if pos < len(text) and text[pos] == "'":
            end = pos + 1
            out = []
            while True:
                if end >= len(text):
                    raise ValueError("unclosed quote in Newick tree")
                if text[end] == "'":
                    if end + 1 < len(text) and text[end + 1] == "'":
                        out.append("'")
                        end += 2
                        continue
                    break
                out.append(text[end])
                end += 1
            pos = end + 1
            return "".join(out)
        start = pos
        while pos < len(text) and text[pos] not in "(),:;[" and not text[pos].isspace():
            pos += 1
        return text[start:pos]

    def subtree():
        nonlocal pos
        skip()
        node = Node()
        if pos < len(text) and text[pos] == "(":
            pos += 1
            while True:
                node.add(subtree())
                skip()
                if pos < len(text) and text[pos] == ",":
                    pos += 1
                    continue
                if pos < len(text) and text[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"unexpected character at position {pos} of the Newick tree")
        node.name = label()
        skip()
        if pos < len(text) and text[pos] == ":":
            pos += 1
            skip()
            start = pos
            while pos < len(text) and text[pos] not in "(),;[" and not text[pos].isspace():
                pos += 1
            node.length = text[start:pos]
        return node

    root = subtree()
    skip()
    if pos < len(text) and text[pos] == ";":
        pos += 1
    skip()
    if pos != len(text):
        raise ValueError(f"unexpected text after the end of the Newick tree, at position {pos}")
    return root


def quote(name):
    if name and any(c in name for c in " ()[]',:;\t"):
        return "'" + name.replace("'", "''") + "'"
    return name


def to_newick(node):
    out = ""
    if node.children:
        out = "(" + ",".join(to_newick(child) for child in node.children) + ")"
    out += quote(node.name)
    if node.length is not None and node.parent is not None:
        out += ":" + node.length
    return out


def add_lengths(a, b):
    if a is None or b is None:
        return a if b is None else b
    try:
        return f"{float(a) + float(b):.9g}"
    except ValueError:
        return b


def remove_leaf(leaf):
    """Remove a leaf, then any node left with no child or a single child. Returns the new root."""
    node = leaf
    parent = node.parent
    while parent is not None:
        parent.children.remove(node)
        node.parent = None
        if parent.children:
            break
        node, parent = parent, parent.parent  # parent left without children: remove it too
    if parent is None:
        return None  # every leaf removed
    if len(parent.children) == 1:
        child = parent.children[0]
        grandparent = parent.parent
        if grandparent is None:
            child.parent = None  # the root kept a single child: the child becomes the root
            child.length = None
        else:
            # the child takes the parent's place: the two branches become one, with the child's support
            index = grandparent.children.index(parent)
            grandparent.children[index] = child
            child.parent = grandparent
            child.length = add_lengths(parent.length, child.length)
    root = parent
    while root.parent is not None:
        root = root.parent
    if len(root.children) == 1:
        root = root.children[0]
        root.parent = None
        root.length = None
    return root


def species_of(name, sep):
    return name.split(sep)[0]


def read_species(path):
    tree = parse_newick(Path(path).read_text())
    return {leaf.name for leaf in tree.leaves() if leaf.name}


def prune(tree, absent):
    root = tree
    for leaf in [leaf for leaf in tree.leaves() if leaf.name in absent]:
        root = remove_leaf(leaf)
        if root is None:
            return None
    return root


def placement(tree_text, absent, seq):
    """Leaf names of the groups around the branch of `seq`, in the tree of the present sequences and `seq`."""
    root = prune(parse_newick(tree_text), absent - {seq})
    leaf = next(leaf for leaf in root.leaves() if leaf.name == seq)
    # unrooted view: neighbours of each node, then step over the nodes left with two neighbours
    def neighbours(node):
        out = list(node.children)
        if node.parent is not None:
            out.append(node.parent)
        return out
    previous, node = leaf, leaf.parent if leaf.parent is not None else leaf.children[0]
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
            if current.is_leaf():
                names.append(current.name)
            stack.extend(n for n in neighbours(current) if id(n) not in seen)
        groups.append(names)
    return groups


def cmd_prune(args):
    species = read_species(args.species_tree)
    tree = parse_newick(Path(args.tree).read_text())
    names = [leaf.name for leaf in tree.leaves()]
    absent = {name for name in names if species_of(name, args.sep) not in species}
    root = prune(tree, absent)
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
        if root is None or len(root.leaves()) < 2:
            message = "fewer than 2 sequences are left once the species not in the species tree are removed"
            print(f"ERROR: {message}", file=log)
            sys.exit(f"ERROR: {message}")
    Path(args.output).write_text(to_newick(root) + ";\n")


def cmd_reintegrate(args):
    species = read_species(args.species_tree)
    tree_text = Path(args.tree).read_text()
    names = [leaf.name for leaf in parse_newick(tree_text).leaves()]
    absent = {name for name in names if species_of(name, args.sep) not in species}
    orthogroup = [line.strip() for line in Path(args.ids).read_text().splitlines() if line.strip()]
    in_orthogroup = set(orthogroup)
    present = [name for name in names if name not in absent]

    added, log_lines = [], []
    for seq in [name for name in names if name in absent]:
        if len(present) < 2:
            log_lines.append(f"not added: {seq} (fewer than 2 sequences of species in the species tree)")
            continue
        groups = placement(tree_text, absent, seq)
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
