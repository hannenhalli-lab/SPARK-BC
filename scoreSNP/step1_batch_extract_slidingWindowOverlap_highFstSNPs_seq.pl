#!/usr/bin/perl -w
use List::Util qw(min max shuffle);
use strict;

### first partition the SNP file 1Kgenomes_phase3_commonSNPs.allAtlAlles.bed to X bins (100..1000)
### one example of a bin file called "1Kgenomes_phase3_commonSNPs.allAtlAlles.bed.bin_1" is listed here.
### In each bin file, extract 20 1KB sliding windows of fasta sequence for each SNP, using samtools

my $binID = shift;
my $ef = "1Kgenomes_phase3_commonSNPs.allAtlAlles.bed.bin_".$binID;
my @elines = `cat $ef`;
$ef=~/^(\S+)\.bed/ or die("$ef ??\n");
my $prefix = $1;
my $out = $prefix.".slidingWindow_2KB_OverlapSNP.DLinput.bin_".$binID;
open(OUT,">$out");

for my $i(0..$#elines){

	my $line = $elines[$i];
	chomp $line;
	my @spline = split(/\t/, $line);
	my $chrom = $spline[0];
	my $snpCoord = $spline[2];
	my $aleStr = $spline[3];
	my @ales = split(/\-/, $aleStr);
	my $rsID = shift @ales;
	shift @ales;### chrom
	shift @ales;### snp position
	my $refAle = shift @ales;
	my @refNTs = split(//, $refAle);
	next if(scalar(@refNTs)>1);	
	my $windowCenter1 = $snpCoord - 200;
	my $windowCenter2 = $snpCoord + 200;
	my $leftBorder = $windowCenter1 - 1000;### 0-based
	next if($leftBorder < 1);
	my $i = $windowCenter1;
	my $from;
	my $to;
	my $windowCenter;
	my $windowDis;
	for($i = $windowCenter1; $i <= $windowCenter2; $i = $i + 20){
		$from = $i - 1000 - 1;
		$to = $from + 1 + 2000;
		my $coord = $chrom.":".$from."-".$to;
		$windowDis = $i - $snpCoord;
		my $seq = `samtools faidx hg19.fa $coord | sed '1d' | tr -d '\n'`;
		$seq = uc($seq);
		my $snpRelaPos = $snpCoord - ($from + 1);
	
		my $ont = substr($seq, $snpRelaPos, 1);
		if($ont ne $refAle){
			die("nt in the seq: $ont is not the same as refAle: $refAle\n");
		}
		my $windowName = "windowDis:".$windowDis;
		print OUT "$seq\t$windowName\t$rsID\-refAle:$refAle\n";
		my @nts = split(//, $seq);
		my $seqL = scalar(@nts);
		foreach my $mutAleStr(@ales){
			my @mutAles = split(/\,/, $mutAleStr);
			foreach my $mutAle(@mutAles){
				my @mutAleNTs = split(//, $mutAle);
				next if(scalar(@mutAleNTs) > 1);
				my @mutSeqNTs = @nts;
				splice(@mutSeqNTs, $snpRelaPos, 1, $mutAle);
				my $mutSeqL = scalar(@mutSeqNTs);
				die("mutSeqL:$mutSeqL\toriginalSeqL:$seqL\n") if($mutSeqL != $seqL);
				my $mutSeq = join("", @mutSeqNTs);
				print OUT "$mutSeq\t$windowName\t$rsID\-mutAle:$mutAle\n";
			}
		}
	}
	if($i < $windowCenter2){
		$from = $windowCenter2 - 1000 - 1;
		$to = $from + 1 + 2000;
		$windowDis = $windowCenter2 - $snpCoord;
		my $coord = $chrom.":".$from."-".$to;
		my $seq = `samtools faidx hg19.fa $coord | sed '1d' | tr -d '\n'`;
		$seq = uc($seq);
		my $snpRelaPos = $snpCoord - ($from + 1);
		my $ont = substr($seq, $snpRelaPos, 1);
		if($ont ne $refAle){
			die("nt in the seq: $ont is not the same as refAle: $refAle\n");
		}
		my $windowName = "windowDis:".$windowDis;
		print OUT "$seq\t$windowName\t$rsID\-refAle:$refAle\n";
		my @nts = split(//, $seq);
		foreach my $mutAleStr(@ales){
			my @mutAles = split(/\,/, $mutAleStr);
			foreach my $mutAle(@mutAles){
				my @mutAleNTs = split(//, $mutAle);
				next if(scalar(@mutAleNTs) > 1);
				my @mutSeqNTs = @nts;
				splice(@mutSeqNTs, $snpRelaPos, 1, $mutAle);
				my $mutSeq = join("", @mutSeqNTs);
				print OUT "$mutSeq\t$windowName\t$rsID\-mutAle:$mutAle\n";
			}
		}
	}
	
}


close OUT;

