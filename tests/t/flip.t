#!/usr/bin/env bash

# Flipping a node with clip-vg -e (reference nodes) and -F (nodes no path visits forward).
# Every case is checked on a PackedGraph and on a HashGraph, the two graphs clip-vg reads, since
# each has its own apply_orientation().

BASH_TAP_ROOT=./bash-tap
. ${BASH_TAP_ROOT}/bash-tap-bootstrap

PATH=..:$PATH

plan tests 45

# Every edge as the two oriented sequences it joins, written the same way whichever strand it is
# read on.  A node flipped in place swaps its sides along with its sequence, so a correct flip
# leaves these unchanged, while an edge left on the wrong side of a flipped node, or a self-loop
# turned into a different kind, does not.  The node sequences in tests/flip are distinct on either
# strand, so this pins down every edge.
edge_prints() { # $1=graph
    vg view "$1" | awk -F'\t' '
        function rc(s,   i, r) { r = ""; for (i = length(s); i > 0; i--) r = r comp[substr(s, i, 1)]; return r }
        BEGIN { comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A" }
        $1 == "S" { seq[$2] = $3 }
        $1 == "L" { a = ($3 == "+") ? seq[$2] : rc(seq[$2]); b = ($5 == "+") ? seq[$4] : rc(seq[$4])
                    x = a ">" b; y = rc(b) ">" rc(a); print (x < y) ? x : y }' | sort
}

# every node as its id and its sequence on whichever strand sorts first: flipping keeps both
node_prints() { # $1=graph
    vg view "$1" | awk -F'\t' '
        function rc(s,   i, r) { r = ""; for (i = length(s); i > 0; i--) r = r comp[substr(s, i, 1)]; return r }
        BEGIN { comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A" }
        $1 == "S" { r = rc($3); print $2, ($3 < r) ? $3 : r }' | sort
}

# each path's number of reverse steps, as "name:count ..."
rev_steps() { # $1=graph
    vg view "$1" | awk -F'\t' '$1 == "P" {n = split($3, s, ","); r = 0; for (i = 1; i <= n; i++) if (s[i] ~ /-$/) r++; print $2 ":" r}' \
        | sort | tr '\n' ' ' | sed 's/ *$//'
}

same() { # $1=before  $2=after  $3=function
    if ! vg validate "$2" > /dev/null 2>&1; then echo "invalid-graph"; return; fi
    "$3" "$1" > .prints-before
    "$3" "$2" > .prints-after
    diff -q .prints-before .prints-after > /dev/null
    echo $?
    rm -f .prints-before .prints-after
}

path_seqs() { # $1=graph
    vg paths -Fv "$1" | sort
}

# GFA has no way to mark a path circular, so set the flag in the JSON
circularize() { # $1=graph  $2=output  $3...=path names
    local g="$1" out="$2"
    shift 2
    vg view -j "$g" > "$out.json"
    for p in "$@"; do
        sed -e "s/\"name\": \"$p\"/\"is_circular\": true, \"name\": \"$p\"/" "$out.json" > "$out.json.tmp"
        mv "$out.json.tmp" "$out.json"
    done
    vg view -Jv "$out.json" 2> /dev/null > "$out.tmp.vg"
    vg convert -p "$out.tmp.vg" > "$out"
    rm -f "$out.json" "$out.tmp.vg"
}

circular_count() { # $1=graph
    vg view -j "$1" | grep -o '"is_circular": true' | wc -l | tr -d ' '
}

# run clip-vg on a packed and a hash copy of a graph and check what flipping must preserve.
# $1=packed input  $2=name  $3=expected rev_steps afterwards  $4...=clip-vg options
check_flips() {
    local in="$1" name="$2" want="$3"
    shift 3
    for fmt in packed hash; do
        local g="$name.$fmt.vg" out="$name.$fmt.flipped.vg"
        if [ $fmt = packed ]; then cp "$in" "$g"; else vg convert -a "$in" > "$g"; fi
        clip-vg "$g" "$@" > "$out"
        is "$?" "0" "$name ($fmt): clip-vg $* runs"
        is "$(same "$g" "$out" path_seqs)" "0" "$name ($fmt): the output validates and every path spells the same sequence"
        is "$(same "$g" "$out" edge_prints)" "0" "$name ($fmt): every edge joins the same oriented sequences"
        is "$(same "$g" "$out" node_prints)" "0" "$name ($fmt): every node keeps its id and its sequence up to strand"
        is "$(rev_steps "$out")" "$want" "$name ($fmt): every visit to a flipped node is reversed"
    done
}

# node 2, flipped for the reference, is visited by four other paths, both ways round, and more
# than once by two of them
vg convert -g flip/multi-visit.gfa -p > multi.vg
is "$(rev_steps multi.vg)" "s1:2 s2:2 s3:1 s4:2 x:1" "multi-visit starts with node 2 backwards on the reference"
check_flips multi.vg multi "s1:0 s2:3 s3:2 s4:3 x:0" -e x

# the three kinds of self-loop: node 2 (flipped for the reference) has all of them, each walked by
# a path; nodes 4, 5 and 6 (flipped by -F) have one each.  Node 7 is on no path and is joined to
# both sides of node 2 and to node 4: it must stay as it is, while its edges follow the flips.
vg convert -g flip/self-loops.gfa -p > loops.vg
is "$(rev_steps loops.vg)" "lf:2 lfr:1 lrf:1 q:4 x:1" "self-loops starts with nodes 2, 4, 5 and 6 backwards"
check_flips loops.vg loops "lf:0 lfr:1 lrf:1 q:0 x:0" -e x -F

# circular paths, among them a single step one on a node flipped for the reference (circ1) and on
# one flipped by -F (circ3).  Rewriting such a step used to leave it on the old node.
vg convert -g flip/circular.gfa -p > circ-lin.vg
circularize circ-lin.vg circ.vg circ1 circ2 circ3
is "$(circular_count circ.vg)" "3" "circular paths are circular going in"
check_flips circ.vg circ "circ1:0 circ2:0 circ3:0 x:0" -e x -F
is "$(circular_count circ.packed.flipped.vg)" "3" "circular paths stay circular (packed)"
is "$(circular_count circ.hash.flipped.vg)" "3" "circular paths stay circular (hash)"

# a reference walked entirely backwards.  Node 4 is visited both ways, so -F leaves it.
vg convert -g flip/ref-rev.gfa -p > rr.vg
check_flips rr.vg rr "s:0 t:4 x:0" -e x -F

rm -f multi*.vg loops*.vg circ*.vg rr*.vg
