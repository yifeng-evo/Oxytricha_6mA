#!/bin/bash
set -e
SIZE="4.5-8kb"
READS=49123
cd ~/48_72hr_part2/24_36hr/intermediate_error/
mkdir mapped_sorted_aligned_intermediate_36h_WT_${SIZE}_ccs_310MIC
cd mapped_sorted_aligned_intermediate_36h_WT_${SIZE}_ccs_310MIC
mkdir reads
mkdir pointer_coverage
mkdir bam
mkdir pysamstats
cd ./reads
split -d -l 4 ~/48_72hr/mapped_sorted_aligned_intermediate_36h_WT_${SIZE}_ccs_310MIC.fastq split
ls split* -v | cat -n | while read n f; do mv -n "$f" "ccs$n"; done
cd ../bam

for i in $(seq 1 $READS); do
        echo $i
        ~/minimap2-2.24_x64-linux/minimap2 -x map-hifi ~/Genomes/uniq_310MAC.fasta ../reads/ccs$i -a |~/samtools-1.15.1/samtools view -bS -|~/samtools-1.15.1/samtools sort -o ccs$i.310MAC.bam
        ~/minimap2-2.24_x64-linux/minimap2 -x map-hifi ~/Genomes/310MIC.fasta ../reads/ccs$i -a |~/samtools-1.15.1/samtools view -bS -|~/samtools-1.15.1/samtools sort -o ccs$i.310MIC.bam
        ~/samtools-1.15.1/samtools index ccs$i.310MAC.bam
        ~/samtools-1.15.1/samtools index ccs$i.310MIC.bam
        pysamstats -f ~/Genomes/uniq_310MAC.fasta -t variation ccs$i.310MAC.bam > ../pysamstats/ccs$i.310MAC.pysamstats
        pysamstats -f ~/Genomes/310MIC.fasta -t variation ccs$i.310MIC.bam > ../pysamstats/ccs$i.310MIC.pysamstats
done

cd ..
cd ..
python3 pointer_coverage.py $READS $SIZE
