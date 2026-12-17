# For each input sequence, keep only the longest ORF reported by TD2.LongOrfs
# (ties: the first one encountered) and clean its id: drop the header description
# and the ORF suffix added by TD2 (".p1", ".p2", ...). Sequences are written in
# their order of first appearance.
# The ORF suffix regex can be overridden with: -v suffix='<regex>'
BEGIN { if (suffix == "") suffix = "[.]p[0-9]+" }

function keep() {
    if (id == "") return
    if (!(id in best_len)) { order[++n] = id; best_len[id] = -1 }
    if (length(seq) > best_len[id]) { best_len[id] = length(seq); best_seq[id] = seq }
}

/^>/ {
    keep()
    id = substr($1, 2)
    sub(suffix "$", "", id)
    seq = ""
    next
}

{ gsub(/[[:space:]]/, ""); seq = seq $0 }

END {
    keep()
    for (i = 1; i <= n; i++) {
        print ">" order[i]
        print best_seq[order[i]]
    }
}
