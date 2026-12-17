# Build the IsoSel isoforms file: one line per sequence, mapping its FASTA id
# (with the leading '>', as IsoSel 2.0 expects) to its species, taken from the
# first field of the SPECIES|GENE|ACCESSION header. IsoSel then keeps the
# best-scoring sequence of each species.
/^>/ {
    split(substr($1, 2), fields, "|")
    print $1 "\t" fields[1]
}
