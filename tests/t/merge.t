#!/usr/bin/env bash

BASH_TAP_ROOT=./bash-tap
. ${BASH_TAP_ROOT}/bash-tap-bootstrap

PATH=..:$PATH
PATH=../deps/hal/bin:$PATH

plan tests 20

maf2hal small/small.maf small.hal
maf2hal small/small2.maf small2.hal
halMergeChroms small.hal,small2.hal merged1.hal
halValidate merged1.hal
is $? 0 "halMergeChroms produces valid hal"
hal2fasta small.hal chimp > chimp.fa
hal2fasta small2.hal chimp >> chimp.fa
hal2fasta merged1.hal chimp > chimp.merge.fa
diff chimp.fa chimp.merge.fa
is $? 0 "halMergeChroms preserves chimp sequence"
hal2fasta small.hal cat > cat.fa
hal2fasta merged1.hal cat > cat.merge.fa
diff cat.fa cat.merge.fa
is $? 0 "halMergeChroms preserves cat sequence"
hal2vg small.hal | vg mod -O - | vg ids -s - > small.vg
hal2vg small2.hal | vg mod -O - | vg ids -s - > small2.vg
hal2vg merged1.hal | vg mod -O - | vg ids -s - > merged1.vg
vg view small.vg | sort > small.gfa
vg view small2.vg | sort > small2.gfa
vg find -x merged1.vg -p cat#0#3:1 -c 1000 | vg ids -s - | vg view - | sort | sed -e 's/_0//g' | sed -e 's/_1//g' | sed -e "s/human chimp cat/chimp human cat/g" > merged1.comp1.gfa
vg find -x merged1.vg -p cow#0#3:1 -c 1000 | vg ids -s - | vg view - | sort | sed -e 's/_0//g' | sed -e 's/_1//g' | sed -e "s/human cow chimp/chimp human cow/g" > merged1.comp2.gfa
diff small.gfa merged1.comp1.gfa
is $? 0 "First component of merged graph identical to first input graph"
diff small2.gfa merged1.comp2.gfa
is $? 0 "Second component of merged graph identical to second input graph"

rm -f small.hal small2.halsmall.vg small2.vg small.gfa small2.gfa
rm -f merged1.hal merged1.vg merged1.comp1.gfa merged1.comp2.gfa
rm -f chimp.fa chimp.merge.fa
rm -f cat.fa cat.merge.fa

### copy paste above but change order ###

maf2hal small/small.maf small.hal
maf2hal small/small2.maf small2.hal
halMergeChroms small2.hal,small.hal merged1.hal
halValidate merged1.hal
is $? 0 "halMergeChroms produces valid hal"
hal2fasta small2.hal chimp > chimp.fa
hal2fasta small.hal chimp >> chimp.fa
hal2fasta merged1.hal chimp > chimp.merge.fa
diff chimp.fa chimp.merge.fa
is $? 0 "halMergeChroms preserves chimp sequence"
hal2fasta small.hal cat > cat.fa
hal2fasta merged1.hal cat > cat.merge.fa
diff cat.fa cat.merge.fa
is $? 0 "halMergeChroms preserves cat sequence"
hal2vg small.hal | vg mod -O - | vg ids -s - > small.vg
hal2vg small2.hal | vg mod -O - | vg ids -s - > small2.vg
hal2vg merged1.hal | vg mod -O - | vg ids -s - > merged1.vg
vg view small.vg | sort > small.gfa
vg view small2.vg | sort > small2.gfa
vg find -x merged1.vg -p cat#0#3:1 -c 1000 | vg ids -s - | vg view - | sort | sed -e 's/_0//g' | sed -e 's/_1//g' | sed -e "s/human chimp cat/chimp human cat/g" > merged1.comp1.gfa
vg find -x merged1.vg -p cow#0#3:1 -c 1000 | vg ids -s - | vg view - | sort | sed -e 's/_0//g' | sed -e 's/_1//g' | sed -e "s/human cow chimp/chimp human cow/g" > merged1.comp2.gfa
diff small.gfa merged1.comp1.gfa
is $? 0 "First component of merged graph identical to first input graph"
diff small2.gfa merged1.comp2.gfa
is $? 0 "Second component of merged graph identical to second input graph"

rm -f small.hal small2.halsmall.vg small2.vg small.gfa small2.gfa
rm -f merged1.hal merged1.vg merged1.comp1.gfa merged1.comp2.gfa
rm -f chimp.fa chimp.merge.fa
rm -f cat.fa cat.merge.fa

### a tree deeper than a star ###

# merge_hals only copies the root and its children, so the rest of a deeper tree must be refused, not dropped
halRandGen --preset small --seed 0 --testRand deep.hal
halMergeChroms deep.hal deep.merged.hal 2> deep.err
isnt $? 0 "halMergeChroms refuses a tree that isn't a star"
grep -q "Genome_1 in deep.hal has children" deep.err
is $? 0 "halMergeChroms names the internal genome"

rm -f deep.hal deep.merged.hal deep.err

### threads, codecs and chunks ###

# the merge with threads and the other codecs, into chunks of a few elements so that the segment arrays
# span several of them and end in a partial one
maf2hal small/small.maf small.hal --hdf5Chunk 7
maf2hal small/small2.maf small2.hal --hdf5Chunk 7
halMergeChroms small.hal,small2.hal merged1.hal
halMergeChroms small.hal,small2.hal merged2.hal --threads 3 --hdf5Chunk 5 --hdf5Codec zstd
halValidate merged2.hal
is $? 0 "halMergeChroms with threads, small chunks and zstd produces valid hal"
hal2maf merged1.hal merged1.maf
hal2maf merged2.hal merged2.maf
diff merged1.maf merged2.maf
is $? 0 "halMergeChroms with threads, small chunks and zstd gives the same alignment"
halStats merged1.hal > merged1.stats
halStats merged2.hal > merged2.stats
diff merged1.stats merged2.stats
is $? 0 "halMergeChroms with threads, small chunks and zstd gives the same genomes"
halMergeChroms small2.hal,small.hal merged3.hal --threads 2 --hdf5Chunk 3 --hdf5Codec lz4
halMergeChroms small2.hal,small.hal merged4.hal
hal2maf merged3.hal merged3.maf
hal2maf merged4.hal merged4.maf
diff merged3.maf merged4.maf
is $? 0 "halMergeChroms with threads, small chunks and lz4 gives the same alignment"

rm -f small.hal small2.hal merged1.hal merged2.hal merged3.hal merged4.hal
rm -f merged1.maf merged2.maf merged3.maf merged4.maf merged1.stats merged2.stats

### leaving a genome out ###

# --ignoreGenomes gives what halRemoveGenome on every input, then the merge, gives
maf2hal small/small.maf small.hal
maf2hal small/small2.maf small2.hal
halMergeChroms small.hal,small2.hal merged1.hal --ignoreGenomes chimp --threads 2
halValidate merged1.hal
is $? 0 "halMergeChroms --ignoreGenomes produces valid hal"
halMergeChroms small.hal,small2.hal merged3.hal --ignoreGenomes human 2> merged3.err
isnt $? 0 "halMergeChroms --ignoreGenomes refuses to leave out the root"
halRemoveGenome small.hal chimp
halRemoveGenome small2.hal chimp
halMergeChroms small.hal,small2.hal merged2.hal
hal2maf merged1.hal merged1.maf
hal2maf merged2.hal merged2.maf
diff merged1.maf merged2.maf
is $? 0 "halMergeChroms --ignoreGenomes gives the alignment of the inputs without the genome"
halStats merged1.hal > merged1.stats
halStats merged2.hal > merged2.stats
diff merged1.stats merged2.stats
is $? 0 "halMergeChroms --ignoreGenomes gives the genomes of the inputs without the genome"

rm -f small.hal small2.hal merged1.hal merged2.hal merged3.hal merged3.err
rm -f merged1.maf merged2.maf merged1.stats merged2.stats
