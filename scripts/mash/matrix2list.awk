#!/bin/bash
# Usage: bash /absolute/path/to/matrix2list.awk /absolute/path/to/mash_triangle.txt
# Input: lower-triangular relaxed-PHYLIP matrix from mash triangle WITHOUT -E.
# The first line is the genome count; each later row contains a genome ID
# followed by distances to earlier genomes. Genome IDs must not contain spaces.
# Output: input filename plus .pairs (three tab-separated columns, no header).
# Do not use this converter on mash triangle -E or mash dist edge lists.
awk '
NR==1 { n=$1; next }
{
  rowname=$1
  names[NR-1]=rowname
  for (i=2; i<=NF; i++) {
    col=names[i-1]
    dist=$i
    print rowname "\t" col "\t" dist
  }
}' "$1" > "$1.pairs"

