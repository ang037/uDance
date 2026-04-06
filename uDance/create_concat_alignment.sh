#!/usr/bin/env bash
set -euo pipefail
# Yueyu Jiang and Metin Balaban

# $1 alignment dir
# $2 bbone
# $3 output dir
# $4 chartype
# $5 num threads
ALNDIR=$1
BBONE=$2
OUTDIR=$3
CHARTYPE=$4
NUMTHREADS=$5
APF=$6
APM=$7
APB=$8
APV=$9
FILTERING=${10}


TDR=$OUTDIR/createconcat
mkdir -p $TDR

cat $ALNDIR/* | grep ">" | sed "s/>//g" | sort -u > $TDR/alltaxa.txt
touch $TDR/alnpaths.txt
ls $ALNDIR | while read aln; do
    # awk instead of wc -L because OSX doesn't have wc -L
    sze=$(sed -e "s/>\(.*\)/@>\1@/g" $ALNDIR/$aln |tr -d "\n"|tr "@" "\n"| sed -n '3p' | awk '{print length}')
    grep ">" $ALNDIR/$aln | sed "s/>//g" | sort -u > $TDR/thistaxa.txt
    comm -23 $TDR/alltaxa.txt $TDR/thistaxa.txt > $TDR/missing.txt
    (cat $ALNDIR/$aln; while read tx; do printf ">$tx\n"; dd if=/dev/zero bs=$sze count=1 2>/dev/null | tr '\0' "-" | tr '\0' '-'; printf "\n"; done < $TDR/missing.txt) | gzip -c - > $TDR/$aln.gz
    echo $TDR/$aln.gz >> $TDR/alnpaths.txt
done
# concatenate all alignments
seqkit concat --quiet -w 0 $(cat $TDR/alnpaths.txt) | gzip -c - > $TDR/concat.fa.gz
# Split into backbone.fa (single-copy, species names) and queries_raw.fa.
# Uses suffix-aware matching so multicopy backbone sequences (e.g. genome_1_0,
# genome_1_1) are recognised as belonging to backbone species genome_1.
# The best representative copy is selected per species and renamed to the
# species name so it aligns with the single-copy backbone tree.
python uDance/split_placement_fasta.py \
    --input    $TDR/concat.fa.gz \
    --tree     $BBONE \
    --backbone-out $OUTDIR/placement/backbone.fa \
    --query-out    $TDR/queries_raw.fa
# Deduplicate query sequences only; write duplicate map for stitch step.
seqkit rmdup --quiet -s -i -w 0 -D $OUTDIR/rm_map.txt \
    $TDR/queries_raw.fa -w 0 -o $OUTDIR/placement/query.fa
rm $TDR/concat.fa.gz $TDR/queries_raw.fa

grep ">" $OUTDIR/placement/backbone.fa | sed "s/>//g" > $TDR/backbone_id_dedup.txt
mapfile -t < $TDR/backbone_id_dedup.txt

# backbone tree with duplicates removed. This tree might potentially have polytomies.
# Polytomies need to be resolved as its required for APPLES-2 (FastTree).
# TODO resolution using raxml
# Extract backbone subtree in pure Python, resolve polytomies, and clamp all
# non-finite or non-positive branch lengths to 1e-6 so that APPLES-2 does not
# crash on inf/nan/zero-length edges (JC-correction overflow etc.).
python -c "
import treeswift as ts, math, sys
backbone_labels = set(line.strip() for line in open('$TDR/backbone_id_dedup.txt') if line.strip())
t = ts.read_tree_newick(open('$BBONE').read())
t = t.extract_tree_with(labels=backbone_labels, suppress_unifurcations=True)
t.is_rooted = False
for c in t.root.children:
    c.resolve_polytomies()
for n in t.traverse_postorder():
    if n.edge_length is None or not math.isfinite(n.edge_length) or n.edge_length <= 0:
        n.edge_length = 1e-6
sys.stdout.write(str(t) + '\n')
" > $OUTDIR/placement/backbone.tree

if [[ "$FILTERING" == "False" ]]; then
  printf "Skipping backbone filtering"
  exit 0
fi
# $1 concat alignment
# $2 bbone
# $3 char
# $4 number of threads
# $5 all alignments dir
bash uDance/filter_backbone.sh $OUTDIR/placement/backbone.fa $OUTDIR/placement/backbone.tree \
      $CHARTYPE $NUMTHREADS $ALNDIR $APF $APM $APB $APV $TDR 2> $OUTDIR/placement/filtering.log > $OUTDIR/placement/filtered.txt

# useless cat
NUMFILT=`cat $OUTDIR/placement/filtered.txt | wc -l`

printf "%d low quality sequences are removed from the backbone. The sequences will not be present in the final tree.\n" $NUMFILT >&2

if [[ "$NUMFILT" -gt 0 ]]; then
  seqkit grep -vf $OUTDIR/placement/filtered.txt $OUTDIR/placement/backbone.fa -w 0 --quiet -o $TDR/backbone.fa
  cp $OUTDIR/placement/backbone.fa $OUTDIR/placement/backbone.fa.bak
  # seqkit grep -f $OUTDIR/placement/filtered.txt $OUTDIR/placement/backbone.fa -w 0 --quiet -o $TDR/query.fa

  mv $TDR/backbone.fa $OUTDIR/placement/backbone.fa
  #cat $TDR/query.fa >> $OUTDIR/placement/query.fa
  #cat $TDR/query.fa > $OUTDIR/placement/query.fa

  nw_prune $OUTDIR/placement/backbone.tree `cat $OUTDIR/placement/filtered.txt` > $TDR/backbone.tree
  mv $TDR/backbone.tree $OUTDIR/placement/backbone.tree
fi

#rm -r $TDR
