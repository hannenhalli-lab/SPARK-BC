#!/bin/bash -I
#$ -S /bin/bash
#$ -cwd
#$ -V
#$ -q dimple.q
#$ -M sakships@ncbs.res.in

#!bin/bash

file_name=("SRR5661611" "SRR5661612" "SRR5661613" "SRR5661614" "SRR5661615" "SRR5661616" "SRR5661617" "SRR5661618" "SRR5661619" "SRR5661620" ) 

for sample in ${file_name[@]}; do
	samtools view -Sb $sample".sam" > $sample".bam"
	samtools view -b -f 0x2 $sample".bam" | samtools view -b -q 25 - > $sample"_filtered.bam"
        samtools sort  -o "sorted_"$sample".bam" $sample"_filtered.bam"
done


