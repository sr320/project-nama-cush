# Count reads with and without a known short deletion, per fish.
#
#   samtools view -F 0x904 -q 20 <fish.bam> <chrom>:<a-20>-<b+20> | awk -v a=<first deleted base> -v b=<last deleted base> -v L=<length> -f 04.11-indel-read-count.awk
#
# A read is counted if it is aligned from 5 bp before a to 5 bp after b. It is a
# deletion read if its CIGAR has a deletion of exactly L bases starting between
# a-3 and b (an indel in a repeat can be written at several positions), and a
# reference read otherwise. Prints deletion reads, then reference reads.
# Used for the 7 bp deletion in LOC120044071 on chr3 (a=81824558, b=81824564, L=7)
# in the eight HiFi fish and the six public genomes.
{ p=$4; c=$6; d=0; while(match(c,/^[0-9]+[MIDNSHP=X]/)){n=substr(c,1,RLENGTH-1)+0; o=substr(c,RLENGTH,1); if(o=="D" && n==L && p>=a-3 && p<=b) d=1; if(o~/[MDN=X]/)p+=n; c=substr(c,RLENGTH+1)}
  if($4<=a-5 && p>=b+5){ if(d) del++; else ref++ } }
END{printf "%d\t%d\n", del+0, ref+0}
