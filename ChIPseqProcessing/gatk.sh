conda activate picard 

acc=("SRR24401609" "SRR24401610" "SRR24401611" "SRR24401612" "SRR24401613" "SRR24401614" "SRR24401615" "SRR24401616" "SRR24401617" "SRR24401618" "SRR24401619" "SRR24401620")
 
name=("z5929_Normal_input" "z5929_Tumour_input" "z8850_Normal_input" "z8850_Tumour_input" "z6122_Normal_input" "z6122_Tumour_input" "z2963_Normal_input" "z2963_Tumour_input" "z8370_Normal_input" "z8370_Tumour_input" "z2086_Normal_input" "z2086_Tumour_input")


for i in ${!acc[@]}; do
    sample=${acc[$i]}
    sample_name=${name[$i]}

    picard AddOrReplaceReadGroups \
        I="${sample}_filtered.bam" \
        O="${sample_name}.bam" \
        RGID=1 RGLB=lib1 RGPL=illumina RGPU=unit1 \
        RGSM="$sample_name"
done

