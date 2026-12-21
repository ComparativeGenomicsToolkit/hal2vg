#!/usr/bin/env bash

BASH_TAP_ROOT=./bash-tap
. ${BASH_TAP_ROOT}/bash-tap-bootstrap

PATH=..:$PATH

plan tests 28

# Graph reference (gref) paths, as vg paths -u writes them: a gref_ copy of each reference path and
# fragments covering the sequence off it.  clip-vg carries them as passengers -- they count as
# coverage nowhere, and are cut wherever a node they visit goes -- so clipping a graph that has them
# must give exactly the graph that clipping it without them gives, with them cut down to it.

seqn() { # $1=length: that many bases of ACGT repeated
    awk -v n="$1" 'BEGIN { s = ""; for (i = 0; i < n; i++) s = s substr("ACGT", (i % 4) + 1, 1); print s }'
}

# REF takes 1 2 6 8.  SAMP leaves it through an insertion 3 4 5 and rejoins it at 6, and the
# minigraph has 3 and 5 but not the 500bp in between.  The minigraph alone takes 7, between 6 and 8.
# The gref covers the insertion with one fragment, 3 4 5, and 7 with another, as a cover built with
# the minigraph among its sources would: cactus excludes it, but nothing here may rely on that.
{
    printf 'H\tVN:Z:1.0\n'
    for n in 1:100 2:100 3:50 4:500 5:50 6:100 7:40 8:100; do
        printf 'S\t%s\t%s\n' "${n%%:*}" "$(seqn ${n##*:})"
    done
    for e in "1 2" "1 3" "2 6" "3 4" "4 5" "5 6" "6 7" "7 8" "6 8"; do
        set -- $e; printf 'L\t%s\t+\t%s\t+\t0M\n' "$1" "$2"
    done
    printf 'P\tREF#0#chr1\t1+,2+,6+,8+\t*\n'
    printf 'P\tSAMP#1#ctg\t1+,3+,4+,5+,6+,8+\t*\n'
    printf 'P\t_MINIGRAPH_#0#s1\t1+,2+,6+,7+,8+\t*\n'
    printf 'P\t_MINIGRAPH_#0#s2\t3+\t*\n'
    printf 'P\t_MINIGRAPH_#0#s3\t5+\t*\n'
} > nogref.gfa
{
    cat nogref.gfa
    printf 'P\tgref_REF#0#chr1\t1+,2+,6+,8+\t*\n'
    printf 'P\tgref_REF#0#chr1_1_alt\t3+,4+,5+\t*\n'
    printf 'P\tgref_REF#0#chr1_2_alt\t7+\t*\n'
} > gref.gfa
vg convert -g nogref.gfa -p > nogref.vg
vg convert -g gref.gfa -p > gref.vg

# what is left of a path: "whole", or its pieces as start-end subranges, or nothing at all.  The
# path is named as in the GFA above: vg reads a PanSN P line as a haplotype path, and may give it
# a phase block (#0) that is dropped here before comparing.
pieces() { # $1=graph  $2=path name
    # name the graph, so that two crashed runs never compare equal
    if ! vg validate "$1" > /dev/null 2>&1; then echo "invalid-graph:$1"; return; fi
    vg paths -E -x "$1" 2> /dev/null | awk -v p="$2" '{
        n = $1; r = "whole"
        if (match(n, /\[[0-9]+-[0-9]+\]$/)) { r = substr(n, RSTART + 1, RLENGTH - 2); n = substr(n, 1, RSTART - 1) }
        sub(/#[0-9]+$/, "", n)
        if (n == p) print r
    }' | sort -t- -k1,1n | tr '\n' ' ' | sed 's/ *$//'
}

has_node() { # $1=graph  $2=node id
    if ! vg validate "$1" > /dev/null 2>&1; then echo "invalid-graph:$1"; return; fi
    vg view "$1" | awk -v n="$2" '$1 == "S" && $2 == n' | wc -l | tr -d ' '
}

# how many steps of a haplotype path point backwards, from the W lines vg writes for it.  Reports
# instead of counting if the graph is unusable or the path is missing, so that a run that lost the
# path can't pass for one that forwardized it.
rev_steps() { # $1=graph  $2=sample  $3=contig
    if ! vg validate "$1" > /dev/null 2>&1; then echo "invalid-graph:$1"; return; fi
    vg view "$1" | awk -v s="$2" -v c="$3" '
        $1 == "W" && $2 == s && $4 == c { found = 1; n += gsub(/</, "<", $7) }
        END { print found ? n + 0 : "no-such-path" }'
}

# clip both graphs with the given options, and print 0 if the one with gref paths, once they are
# taken out, is the other line for line
same_as_without() { # $@=clip-vg options
    clip-vg nogref.vg "$@" > out-nogref.vg 2> /dev/null
    clip-vg gref.vg "$@" > out-gref.vg 2> /dev/null
    if ! vg validate out-gref.vg > /dev/null 2>&1; then echo "invalid-graph"; return; fi
    diff <(vg view out-nogref.vg | grep -v '^H' | sort) \
         <(vg paths -d -S gref_REF -x out-gref.vg | vg view - | grep -v '^H' | sort) > /dev/null
    echo $?
}

# --- as cactus clips: -u against the minigraph, which it then drops ------------------------------

cactus_clip="-f -e REF -d _MINIGRAPH_ -u 400 -a _MINIGRAPH_"
is "$(same_as_without $cactus_clip)" "0" "clipping with gref paths gives the graph clipping without them does"
is "$(has_node out-gref.vg 4)" "0" "the unaligned run goes although a gref fragment covers it"
is "$(pieces out-gref.vg 'gref_REF#0#chr1_1_alt')" "0-50 550-600" "the gref fragment is cut around it, in its own coordinates"
is "$(has_node out-gref.vg 7)" "0" "-d drops a node only the minigraph and the gref are on"
is "$(pieces out-gref.vg 'gref_REF#0#chr1_2_alt')" "" "and the gref fragment on it goes with it"
is "$(pieces out-gref.vg 'gref_REF#0#chr1')" "whole" "the gref copy of the reference is left whole"
is "$(pieces out-gref.vg 'SAMP#1#ctg')" "0-150 650-900" "the haplotype is clipped as it would be without the gref"

# -k extends the clipped intervals with the same test for aligned that -u uses
is "$(same_as_without $cactus_clip -k 1000 -T 0.25)" "0" "-k with gref paths gives the graph -k without them does"

# -o reports what was clipped, which the gref paths are not
clip-vg nogref.vg $cactus_clip -o nogref.bed > /dev/null 2>&1
clip-vg gref.vg $cactus_clip -o gref.bed > /dev/null 2>&1
[ -s nogref.bed ] && diff <(sort nogref.bed) <(sort gref.bed) > /dev/null
is "$?" "0" "-o reports the intervals it reports without gref paths"
is "$(grep -c '^gref_' gref.bed)" "0" "-o reports nothing of the gref paths"

rm -f nogref.bed gref.bed

# --- without -a, aligned means on another path, and a gref path is not one -------------------------

# no -f either: a clipped node the gref is on is not a node two paths are on
clip-vg gref.vg -e REF -u 400 > out-gref.vg 2> no-anchor.err
is "$?" "0" "a gref path on a clipped node does not stop clipping without -f"
is "$(same_as_without -e REF -u 400)" "0" "-u without -a gives the graph it gives without gref paths"
is "$(has_node out-gref.vg 4)" "0" "a node only the haplotype and the gref are on is unaligned"
is "$(pieces out-gref.vg 'gref_REF#0#chr1_1_alt')" "0-50 550-600" "and the gref fragment is cut around it"
is "$(same_as_without -f -e REF -u 400 -k 1000 -T 0.25)" "0" "so is -k without -a"

rm -f no-anchor.err

# --- -m clips short paths, and never a gref path ------------------------------------------------

clip-vg gref.vg -f -e REF -m 60 > out-gref.vg 2> /dev/null
is "$(pieces out-gref.vg 'gref_REF#0#chr1_2_alt')" "whole" "-m leaves a gref fragment shorter than it alone"
is "$(same_as_without -f -e REF -m 60)" "0" "-m gives the graph it gives without gref paths"

# --- a BED interval on a gref path cuts it as asked, and no more ---------------------------------

# a BED names a path exactly as the graph does, phase block and all
printf '%s\t0\t50\n' "$(vg paths -L -x gref.vg | grep '^gref_REF#0#chr1_1_alt')" > gref-cut.bed
clip-vg gref.vg -e REF -b gref-cut.bed > out-gref.vg 2> /dev/null
is "$(pieces out-gref.vg 'gref_REF#0#chr1_1_alt')" "50-600" "a BED interval cuts a gref path as asked"
is "$(vg stats -N out-gref.vg)" "8" "and takes no node with it"

# an interval that ends inside a node divides it, as it would for any path: the graph keeps all of
# its sequence, in more nodes
printf '%s\t100\t200\n' "$(vg paths -L -x gref.vg | grep '^gref_REF#0#chr1_1_alt')" > gref-cut.bed
clip-vg gref.vg -e REF -b gref-cut.bed > out-gref.vg 2> /dev/null
is "$(pieces out-gref.vg 'gref_REF#0#chr1_1_alt')" "0-100 200-600" "a BED interval inside a node cuts a gref path there"
is "$(vg stats -l out-gref.vg)" "$(vg stats -l gref.vg)" "and takes no sequence with it"
is "$(vg stats -N out-gref.vg)" "10" "but divides the node it is inside"

rm -f gref-cut.bed out-gref.vg out-nogref.vg

rm -f nogref.gfa gref.gfa nogref.vg gref.vg

# --- -F flips nodes no path walks forward, whichever way a gref path walks them --------------------

# SAMP walks 2 backwards between two reference nodes.  The gref walks it forwards, as no cover from
# SAMP would, but which way a gref path goes is no evidence of anything.
{
    printf 'H\tVN:Z:1.0\n'
    for n in 1 2 3; do printf 'S\t%s\t%s\n' "$n" "$(seqn 20)"; done
    printf 'L\t1\t+\t3\t+\t0M\nL\t1\t+\t2\t-\t0M\nL\t2\t-\t3\t+\t0M\n'
    printf 'P\tREF#0#chr1\t1+,3+\t*\n'
    printf 'P\tSAMP#1#ctg\t1+,2-,3+\t*\n'
} > nogref.gfa
{
    cat nogref.gfa
    printf 'P\tgref_REF#0#chr1_1_alt\t2+\t*\n'
} > gref.gfa
vg convert -g nogref.gfa -p > nogref.vg
vg convert -g gref.gfa -p > gref.vg

is "$(same_as_without -e REF -F)" "0" "-F with gref paths gives the graph -F without them does"
is "$(rev_steps gref.vg SAMP ctg) $(rev_steps out-gref.vg SAMP ctg)" "1 0" "-F flips a node the gref alone walks forward"
vg paths -Fv gref.vg | sort > seq-before.fa
vg paths -Fv out-gref.vg | sort > seq-after.fa
diff seq-before.fa seq-after.fa > /dev/null
is "$?" "0" "flipping it leaves what every path spells, the gref included"

rm -f nogref.gfa gref.gfa nogref.vg gref.vg out-gref.vg out-nogref.vg seq-before.fa seq-after.fa

# --- -e naming the gref paths makes them references, not passengers ----------------------------

# with -e gref_REF the gref copy is the reference: it is forwardized and clipped around like one,
# and REF itself is just another path.  A node only the gref fragment and SAMP are on is then on two
# paths, so -u without -a leaves it.
{
    printf 'H\tVN:Z:1.0\n'
    for n in 1:100 2:100 3:500 4:100; do printf 'S\t%s\t%s\n' "${n%%:*}" "$(seqn ${n##*:})"; done
    printf 'L\t1\t+\t2\t+\t0M\nL\t1\t+\t3\t+\t0M\nL\t2\t+\t4\t+\t0M\nL\t3\t+\t4\t+\t0M\n'
    printf 'P\tREF#0#chr1\t1+,2+,4+\t*\n'
    printf 'P\tSAMP#1#ctg\t1+,3+,4+\t*\n'
    printf 'P\tgref_REF#0#chr1\t1+,2+,4+\t*\n'
    printf 'P\tgref_REF#0#chr1_1_alt\t3+\t*\n'
} > named.gfa
vg convert -g named.gfa -p > named.vg
clip-vg named.vg -f -e gref_REF -u 400 > named-out.vg 2> /dev/null
is "$(has_node named-out.vg 3)" "1" "-e gref_ makes the gref paths count as coverage"
clip-vg named.vg -f -e REF -u 400 > named-out.vg 2> /dev/null
is "$(has_node named-out.vg 3)" "0" "where -e REF does not"
is "$(pieces named-out.vg 'gref_REF#0#chr1_1_alt')" "" "and a gref fragment with nothing left goes"

rm -f named.gfa named.vg named-out.vg
