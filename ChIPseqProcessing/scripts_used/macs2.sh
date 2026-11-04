treatment="/storage3/sakships/shan/ER_chip/BAM/"

ER=("SRR5661587" "SRR5661588" "SRR5661589" "SRR5661590" "SRR5661591" "SRR5661592" "SRR5661593" "SRR5661594" "SRR5661595" "SRR5661596")
ctr=("SRR5661611" "SRR5661612" "SRR5661613" "SRR5661614" "SRR5661615" "SRR5661616" "SRR5661617" "SRR5661618" "SRR5661619" "SRR5661620")
id=("T2_JG2B" "T3_JG3B-2" "T4_JG4B-2" "T5_JG5B-1" "T7_JG10A" "T9_JG9B" "T10_JG10B" "T11_JG11B" "T12_JG15B" "T14_JG7B")

for i in ${!ER[@]}; do
	treat_f=${ER[$i]}
	ctr_f=${ctr[$i]}
	name=${id[$i]}

	macs2 callpeak -t $treatment$treat_f"_sorted.bam" -c "sorted_"$ctr_f".bam" --outdir $name -n $name 

done 

