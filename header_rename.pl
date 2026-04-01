#!/usr/bin/perl -w
#Reformat RMATs fasta headers with gene names

my $gff = shift;
my $fa = shift;


my %dat=();
open (IN, $gff) or die "ERROR F1";
while(<IN>){
	if (/\s+mRNA\s+\d+.*ID=(.*);Parent=(.*);GeneName=\"?(.*)\"?/){
		my $transcript = $1;
		my $parent = $2;
		my $gene = $3;
		$dat{$transcript}{parent} = $parent;
		$dat{$transcript}{gene} = $gene;
	}
	if (/\s+mRNA\s+\d+.*ID=(.*);GeneName=\"?(.*)\"?;Parent=(.*)/){
		my $transcript = $1;
		my $parent = $3;
		my $gene = $2;
		$dat{$transcript}{parent} = $parent;
		$dat{$transcript}{gene} = $gene;
	}

}
close(IN);

my $out = "tmp.fa";
open(OUT, ">".$out) or die "ERROR OUT\n";

open(FA, $fa) or die "ERROR FA\n";
while(<FA>){
	if(/>(.*)\|(.*)gene=/){
		my $tid = $1;
		my $infor = $2;
		if (defined $dat{$tid}){
			print OUT ">AS_".$tid."_".$dat{$tid}{gene}."|".$infor."gene=".$dat{$tid}{gene}." geneID=".$dat{$tid}{parent}." transcriptID=".$tid."\n";
		} else {
			print "ERROR MISSING ID MAPPING ".$tid."\n";
			exit(2);
		}
	} else {
		print OUT $_;
	}
}
close(FA);



1;
