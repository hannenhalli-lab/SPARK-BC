csvtk -t filter2 -f '${ER.Status}=="Positive"' /Users/singha30/DataAndAnalysis/TMEvMutation/input/TCGA-BRCA/clinical_data.txt > BRCA_clinical_ERpositive.txt
csvtk -t filter2 -f '${ER.Status}=="Negative"' /Users/singha30/DataAndAnalysis/TMEvMutation/input/TCGA-BRCA/clinical_data.txt > BRCA_clinical_ERnegative.txt


expression_file=~/DataAndAnalysis/TMEvMutation/input/TCGA-BRCA/genes/TCGA-BRCA_primary_TPMs.txt
#strata="PAM50"


covaraites="age,purity"
strata="stage_class"




#####pre processing of the input file to normalize, log transform and then bring in the desired sample (rows) by genes (columns) format
echo "bash --> prcesssing bulk gene expression file for ORACLE analysis.."

processed_file=$(mktemp)
#Rscript ../TMEvMutation/R/script_process_geneExpression.R  \
Rscript ../ECM_Stiffness/codebase/R/script_process_geneExpression.R  \
	--input_file $expression_file \
	--log_transform yes \
	--quantile_normalize yes \
	--remove_median 1 \
	--output_file $processed_file \
	--show_message yes


header_file=header_file_${project_name}
temp_file=$(mktemp)

csvtk -t transpose $processed_file > ${processed_file}_transposed

../TMEvMutation/bash/add_tcga_samples.sh ${processed_file}_transposed H | csvtk -t cut -f -H > $temp_file


clinical_file="BRCA_clinical_ERnegative.txt"
output_file="TCGA-BRCA_clinical_ERnegative-purity"

Rscript ../TMEvMutation/R/script_cox_regression.R \
	--feature_file $temp_file \
	--clinical_file $clinical_file \
	--covariates $covaraites \
	--samples_along "rows" \
	--output_file $output_file


