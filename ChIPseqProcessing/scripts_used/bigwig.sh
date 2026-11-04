
acc=("SRR5661611" "SRR5661612" "SRR5661613" "SRR5661614" "SRR5661615" "SRR5661616" "SRR5661617" "SRR5661618" "SRR5661619" "SRR5661620")
name=("T2_JG2B-Control-INPUT" "T3_JG3B-2-Control-INPUT" "T4_JG4B-2-Control-INPUT" "T5_JG5B-1-Control-INPUT" "T7_JG10A-Control-INPUT" \
"T9_JG9B-Control-INPUT" "T10_JG10B-Control-INPUT" "T11_JG11B-Control-INPUT" "T12_JG15B-Control-INPUT" "T14_JG7B-Control-INPUT")

for i in ${!acc[@]}; do
	sample=${acc[$i]}
	sample_name=${name[$i]}

	bamCoverage -b "sorted_"$sample".bam" -o $sample_name".bigwig" -p 25 --normalizeUsing CPM

done   
