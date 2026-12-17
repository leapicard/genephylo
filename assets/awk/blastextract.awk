# Extract the sequence accessions from tabular BLAST results (-outfmt '6 sseqid staxids sscinames').
# sseqid is written as db|ACCESSION|, so every field between the first and the
# last '|' is printed, one per line.
BEGIN { FS = "|" }
{
    for (i = 2; i < NF; i++) print $i
}
