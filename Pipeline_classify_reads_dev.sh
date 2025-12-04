#!/bin/bash
set -e
SIZE="9-14kb" # change this
MOVIE="m64163_210926_081138" #change this

#echo "demux ccs"
#~/smrtlink/smrtcmds/bin/lima --ccs $MOVIE.ccs.bam barcodes.fasta $MOVIE.ccs.demux.bam --same --peek-guess --split-bam-named --min-score 26
echo "310MAC perfect alignment"
#~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MAC.mmi $MOVIE.ccs.demux.bc1001--bc1001.bam sorted_aligned_24h_WT_${SIZE}_ccs_310MAC.bam --preset CCS --sort
#~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MAC.mmi $MOVIE.ccs.demux.bc1002--bc1002.bam sorted_aligned_36h_WT_${SIZE}_ccs_310MAC.bam --preset CCS --sort
#~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MAC.mmi $MOVIE.ccs.demux.bc1004--bc1004.bam sorted_aligned_24h_MT_${SIZE}_ccs_310MAC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MAC.mmi $MOVIE.ccs.demux.bc1006--bc1006.bam sorted_aligned_36h_MT_${SIZE}_ccs_310MAC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_24h_WT_${SIZE}_ccs_310MAC.sam sorted_aligned_24h_WT_${SIZE}_ccs_310MAC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_36h_WT_${SIZE}_ccs_310MAC.sam sorted_aligned_36h_WT_${SIZE}_ccs_310MAC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_24h_MT_${SIZE}_ccs_310MAC.sam sorted_aligned_24h_MT_${SIZE}_ccs_310MAC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_36h_MT_${SIZE}_ccs_310MAC.sam sorted_aligned_36h_MT_${SIZE}_ccs_310MAC.bam
python3 mapped_sam_MAC.py sorted_aligned_24h_WT_${SIZE}_ccs_310MAC.sam
python3 mapped_sam_MAC.py sorted_aligned_36h_WT_${SIZE}_ccs_310MAC.sam
python3 mapped_sam_MAC.py sorted_aligned_24h_MT_${SIZE}_ccs_310MAC.sam
python3 mapped_sam_MAC.py sorted_aligned_36h_MT_${SIZE}_ccs_310MAC.sam
rm sorted_aligned_*_${SIZE}_ccs_310MAC.sam
echo "510MAC perfect alignment"
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/510MAC.mmi $MOVIE.ccs.demux.bc1001--bc1001.bam sorted_aligned_24h_WT_${SIZE}_ccs_510MAC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/510MAC.mmi $MOVIE.ccs.demux.bc1002--bc1002.bam sorted_aligned_36h_WT_${SIZE}_ccs_510MAC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/510MAC.mmi $MOVIE.ccs.demux.bc1004--bc1004.bam sorted_aligned_24h_MT_${SIZE}_ccs_510MAC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/510MAC.mmi $MOVIE.ccs.demux.bc1006--bc1006.bam sorted_aligned_36h_MT_${SIZE}_ccs_510MAC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_24h_WT_${SIZE}_ccs_510MAC.sam sorted_aligned_24h_WT_${SIZE}_ccs_510MAC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_36h_WT_${SIZE}_ccs_510MAC.sam sorted_aligned_36h_WT_${SIZE}_ccs_510MAC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_24h_MT_${SIZE}_ccs_510MAC.sam sorted_aligned_24h_MT_${SIZE}_ccs_510MAC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_36h_MT_${SIZE}_ccs_510MAC.sam sorted_aligned_36h_MT_${SIZE}_ccs_510MAC.bam
python3 mapped_sam_MAC.py sorted_aligned_24h_WT_${SIZE}_ccs_510MAC.sam
python3 mapped_sam_MAC.py sorted_aligned_36h_WT_${SIZE}_ccs_510MAC.sam
python3 mapped_sam_MAC.py sorted_aligned_24h_MT_${SIZE}_ccs_510MAC.sam
python3 mapped_sam_MAC.py sorted_aligned_36h_MT_${SIZE}_ccs_510MAC.sam
rm sorted_aligned_*_${SIZE}_ccs_510MAC.sam

cat mapped_zmw_sorted_aligned_24h_WT_${SIZE}_ccs_510MAC.sam mapped_zmw_sorted_aligned_24h_WT_${SIZE}_ccs_310MAC.sam | sort -u > mapped_zmw_sorted_aligned_24h_WT_${SIZE}_ccs_MAC.txt
cat mapped_zmw_sorted_aligned_36h_WT_${SIZE}_ccs_510MAC.sam mapped_zmw_sorted_aligned_36h_WT_${SIZE}_ccs_310MAC.sam | sort -u > mapped_zmw_sorted_aligned_36h_WT_${SIZE}_ccs_MAC.txt
cat mapped_zmw_sorted_aligned_24h_MT_${SIZE}_ccs_510MAC.sam mapped_zmw_sorted_aligned_24h_MT_${SIZE}_ccs_310MAC.sam | sort -u > mapped_zmw_sorted_aligned_24h_MT_${SIZE}_ccs_MAC.txt
cat mapped_zmw_sorted_aligned_36h_MT_${SIZE}_ccs_510MAC.sam mapped_zmw_sorted_aligned_36h_MT_${SIZE}_ccs_310MAC.sam | sort -u > mapped_zmw_sorted_aligned_36h_MT_${SIZE}_ccs_MAC.txt
echo "bamsieve noMAC"
~/smrtlink/smrtcmds/bin/bamsieve $MOVIE.ccs.demux.bc1001--bc1001.bam noMAC_24h_WT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_24h_WT_${SIZE}_ccs_MAC.txt 
~/smrtlink/smrtcmds/bin/bamsieve $MOVIE.ccs.demux.bc1002--bc1002.bam noMAC_36h_WT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_36h_WT_${SIZE}_ccs_MAC.txt 
~/smrtlink/smrtcmds/bin/bamsieve $MOVIE.ccs.demux.bc1004--bc1004.bam noMAC_24h_MT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_24h_MT_${SIZE}_ccs_MAC.txt 
~/smrtlink/smrtcmds/bin/bamsieve $MOVIE.ccs.demux.bc1006--bc1006.bam noMAC_36h_MT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_36h_MT_${SIZE}_ccs_MAC.txt 
echo "310MIC perfect alignment"
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi noMAC_24h_WT_${SIZE}_ccs.bam sorted_aligned_noMAC_24h_WT_${SIZE}_ccs_310MIC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi noMAC_36h_WT_${SIZE}_ccs.bam sorted_aligned_noMAC_36h_WT_${SIZE}_ccs_310MIC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi noMAC_24h_MT_${SIZE}_ccs.bam sorted_aligned_noMAC_24h_MT_${SIZE}_ccs_310MIC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi noMAC_36h_MT_${SIZE}_ccs.bam sorted_aligned_noMAC_36h_MT_${SIZE}_ccs_310MIC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_noMAC_24h_WT_${SIZE}_ccs_310MIC.sam sorted_aligned_noMAC_24h_WT_${SIZE}_ccs_310MIC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_noMAC_36h_WT_${SIZE}_ccs_310MIC.sam sorted_aligned_noMAC_36h_WT_${SIZE}_ccs_310MIC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_noMAC_24h_MT_${SIZE}_ccs_310MIC.sam sorted_aligned_noMAC_24h_MT_${SIZE}_ccs_310MIC.bam
~/smrtlink/smrtcmds/bin/samtools view -h -o sorted_aligned_noMAC_36h_MT_${SIZE}_ccs_310MIC.sam sorted_aligned_noMAC_36h_MT_${SIZE}_ccs_310MIC.bam
python3 mapped_sam_MIC.py sorted_aligned_noMAC_24h_WT_${SIZE}_ccs_310MIC.sam
python3 mapped_sam_MIC.py sorted_aligned_noMAC_36h_WT_${SIZE}_ccs_310MIC.sam
python3 mapped_sam_MIC.py sorted_aligned_noMAC_24h_MT_${SIZE}_ccs_310MIC.sam
python3 mapped_sam_MIC.py sorted_aligned_noMAC_36h_MT_${SIZE}_ccs_310MIC.sam
rm sorted_aligned_noMAC_*_${SIZE}_ccs_310MIC.sam
mv mapped_zmw_sorted_aligned_noMAC_24h_WT_${SIZE}_ccs_310MIC.sam mapped_zmw_sorted_aligned_noMAC_24h_WT_${SIZE}_ccs_310MIC.txt
mv mapped_zmw_sorted_aligned_noMAC_36h_WT_${SIZE}_ccs_310MIC.sam mapped_zmw_sorted_aligned_noMAC_36h_WT_${SIZE}_ccs_310MIC.txt
mv mapped_zmw_sorted_aligned_noMAC_24h_MT_${SIZE}_ccs_310MIC.sam mapped_zmw_sorted_aligned_noMAC_24h_MT_${SIZE}_ccs_310MIC.txt
mv mapped_zmw_sorted_aligned_noMAC_36h_MT_${SIZE}_ccs_310MIC.sam mapped_zmw_sorted_aligned_noMAC_36h_MT_${SIZE}_ccs_310MIC.txt
echo "bamsieve intermediate"
~/smrtlink/smrtcmds/bin/bamsieve noMAC_24h_WT_${SIZE}_ccs.bam intermediate_24h_WT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_noMAC_24h_WT_${SIZE}_ccs_310MIC.txt
~/smrtlink/smrtcmds/bin/bamsieve noMAC_36h_WT_${SIZE}_ccs.bam intermediate_36h_WT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_noMAC_36h_WT_${SIZE}_ccs_310MIC.txt
~/smrtlink/smrtcmds/bin/bamsieve noMAC_24h_MT_${SIZE}_ccs.bam intermediate_24h_MT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_noMAC_24h_MT_${SIZE}_ccs_310MIC.txt
~/smrtlink/smrtcmds/bin/bamsieve noMAC_36h_MT_${SIZE}_ccs.bam intermediate_36h_MT_${SIZE}_ccs.bam --blacklist mapped_zmw_sorted_aligned_noMAC_36h_MT_${SIZE}_ccs_310MIC.txt

~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi intermediate_24h_WT_${SIZE}_ccs.bam sorted_aligned_intermediate_24h_WT_${SIZE}_ccs_310MIC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi intermediate_36h_WT_${SIZE}_ccs.bam sorted_aligned_intermediate_36h_WT_${SIZE}_ccs_310MIC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi intermediate_24h_MT_${SIZE}_ccs.bam sorted_aligned_intermediate_24h_MT_${SIZE}_ccs_310MIC.bam --preset CCS --sort
~/smrtlink/smrtcmds/bin/pbmm2 align ~/Genomes/310MIC.mmi intermediate_36h_MT_${SIZE}_ccs.bam sorted_aligned_intermediate_36h_MT_${SIZE}_ccs_310MIC.bam --preset CCS --sort

echo "Intermediate STATS"
echo "24h_WT"
~/smrtlink/smrtcmds/bin/samtools view -b -F 4 sorted_aligned_intermediate_24h_WT_${SIZE}_ccs_310MIC.bam|~/smrtlink/smrtcmds/bin/samtools bam2fq -  > mapped_sorted_aligned_intermediate_24h_WT_${SIZE}_ccs_310MIC.fastq
echo "36h_WT"
~/smrtlink/smrtcmds/bin/samtools view -b -F 4 sorted_aligned_intermediate_36h_WT_${SIZE}_ccs_310MIC.bam|~/smrtlink/smrtcmds/bin/samtools bam2fq -  > mapped_sorted_aligned_intermediate_36h_WT_${SIZE}_ccs_310MIC.fastq
echo "24h_MT"
~/smrtlink/smrtcmds/bin/samtools view -b -F 4 sorted_aligned_intermediate_24h_MT_${SIZE}_ccs_310MIC.bam|~/smrtlink/smrtcmds/bin/samtools bam2fq -  > mapped_sorted_aligned_intermediate_24h_MT_${SIZE}_ccs_310MIC.fastq
echo "36h_MT"
~/smrtlink/smrtcmds/bin/samtools view -b -F 4 sorted_aligned_intermediate_36h_MT_${SIZE}_ccs_310MIC.bam|~/smrtlink/smrtcmds/bin/samtools bam2fq -  > mapped_sorted_aligned_intermediate_36h_MT_${SIZE}_ccs_310MIC.fastq
ubuntu@ip-172-31-40-252:~/24_36hr$

