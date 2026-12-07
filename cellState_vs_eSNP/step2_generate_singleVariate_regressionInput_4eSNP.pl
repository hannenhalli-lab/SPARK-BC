#!/usr/bin/perl -w

use strict;

my $cat = shift;### malignant or fibroblast or endothelial
my %ERpSamples = ();
my $clF = "clinical_data_BRCA.txt";
my %sample2age = ();
my %sample2purity = ();### tumor purity
open(IN0, $clF) or die("cannot open $clF\n");
while(my $line = <IN0>){
	chomp $line;
	next if($line=~/^sample/);
	my @spline = split(/\t/, $line);
	my $sample = $spline[0];
	my $age = $spline[3];
	next if($age eq "NA");
	my $purity = $spline[-1];
	my $ERpStat = $spline[11];
	next unless($ERpStat eq "Positive");
	$sample2age{$sample} = $age;
	$sample2purity{$sample} = $purity;
}

close IN0;



my %state2sampleGSEA = ();
my $dir = "/path/to/your/data/".$cat;
my $expF = $dir."/all_cellstate_ssgsea_scores.txt";


############## starting from here!!!!!!
open(IN1, $expF) or die("cannot open $expF\n");

my %idx2state = ();
while(my $line = <IN1>){
	chomp $line;
	if($line=~/^\#/){
		my @spline = split(/\t/, $line);
		
		for my $i(1..$#spline){
			$spline[$i]=~/^(\S+)\_gene_markers/ or die("$spline[$i]\n");
			my $state = $1;
			$idx2state{$i} = $state;
		}
		last;
	}
}


while(my $line = <IN1>){
	chomp $line;
	my @spline = split(/\t/, $line);
	my $sample = $spline[0];
	next unless(exists($sample2age{$sample}));
	
	for my $i(1..$#spline){
		my $state = $idx2state{$i};
		my $ssgsea = $spline[$i];
		$state2sampleGSEA{$state}{$sample} = $ssgsea;
	}
}

close IN1;

my $snpPrf = "TCGA_BRCA_snpScore_4regression_covariates.dataframe";
my %idx2eSNP = ();
my %sample2eSNP = ();
open(IN2, $snpPrf) or die("cannot open $snpPrf\n");
while(my $line=<IN2>){
	chomp $line;
	if($line=~/sampleID/){
		my @spline = split(/\t/, $line);
		for my $i(2..$#spline-1){
			my $eSNP = $spline[$i];
			$idx2eSNP{$i} = $eSNP;
		}
	}
	last;
}

while(my $line = <IN2>){
	chomp $line;
	my @spline = split(/\t/, $line);
	my $sample = $spline[1];
	unless(exists($sample2age{$sample})){
		warn("sample $sample is not ERp\n");
		next;
	}
	
	for my $i(2..$#spline-1){
		unless(exists($idx2eSNP{$i})){
			die("the $i th element does not exist in the SNP line\n");
		}
		my $eSNP = $idx2eSNP{$i};
		my $eSNPn = $spline[$i];
		$sample2eSNP{$sample}{$eSNP} = $eSNPn;
#		print("sample:$sample\teSNP:$eSNP\teSNPn:$eSNPn\n");
	}
}
close IN2;

#=pad
for my $idx(keys(%idx2eSNP)){
	my $eSNP = $idx2eSNP{$idx};
	my @states = keys(%state2sampleGSEA);
	foreach my $state(@states){
		my @samples = keys(%{$state2sampleGSEA{$state}});
		my $out = $dir."/eSNP_".$eSNP."_cellState_".$state."_GSEA_regressionInput.dataframe";
		open(OUT,">$out");
		my $n = 0;
		print OUT "\tsample\tssGSEA\t$eSNP\tage\tpurity\n";
		foreach my $sample(@samples){
			
			my $ssgsea = $state2sampleGSEA{$state}{$sample};
			unless(exists($sample2eSNP{$sample}{$eSNP})){
				warn("$sample does not have eSNP profile\n");
				next;
			}
			$n++;
			my $eSNPn = $sample2eSNP{$sample}{$eSNP};
			my $age = $sample2age{$sample};
			my $purity = $sample2purity{$sample};
			print OUT "$n\t$sample\t$ssgsea\t$eSNPn\t$age\t$purity\n";
		}
		close OUT;
		
	}

}

			
