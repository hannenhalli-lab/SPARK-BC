
#!/bin/bash -I
#$ -S /bin/bash
#$ -cwd
#$ -V
#$ -q dimple.q
#$ -M sakships@ncbs.res.in

#!bin/bash

genome="/home/dnotani/sakships/genomes/hg38_bowtie2_index/hg38"
conda init
conda activate chip


raw_dir="/storage3/sakships/shan/ER_chip"
file_name=("SRR5661611" "SRR5661612" "SRR5661613" "SRR5661614" "SRR5661615" "SRR5661616" "SRR5661617" "SRR5661618" "SRR5661619" "SRR5661620" ) 


for sample in ${file_name[@]}; do
	bowtie2 -x $genome  -p 30 -1 $raw_dir/$sample"_1.fastq.gz" -2 $raw_dir/$sample"_2.fastq.gz"  -S $sample".sam"

done


