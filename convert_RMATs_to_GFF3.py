#!/usr/bin/python3
# Convert RMATs Output into GFF3 
# 

#used to get cmd line arguments 
import argparse, glob, re

#Read command line arguments and create help documentation using argparse
parser = argparse.ArgumentParser(
	description=''' Convert RMATs output into GFF3 ready for sequence extaction - James Wright 2024 ''')

parser.add_argument('--inputdir', '-i', dest='indir', help='RMATS Output Directory with FromGTF files to Convert.', required=True)
#parser.add_argument('--type', '-t', dest='astype', help='Type of Alt Splicing in the input file. (SE, A3SS, A5SS, RI, MXE)', required=True)
parser.add_argument('--prefix', '-o', dest='pre', default='', help='Set FA header prefix and output file prefix. Default=')

def generateGFFline(chrom, astype, featureType, start, end, strand, ID, Parent="", GeneName=""):

	attributes = f"ID={ID};GeneName={GeneName}"
	if Parent:
		attributes += f";Parent={Parent}"
	
	gff_line = f"{chrom}\t{astype}\t{featureType}\t{start}\t{end}\t.\t{strand}\t.\t{attributes}\n"
	return gff_line

args = parser.parse_args()

#Set output GFF file name and open for writing
outGFF = args.pre + ".ExtractedAS.gff3"
GFF = open(outGFF, 'w') 

GFF.write("##gff-version 3\n")

# Loop each cluster file in the directory open the file and loop each line
for infile in glob.glob(args.indir +'/fromGTF.*.txt'):

	astype = re.match(r'.*fromGTF\.(\w+)\.txt', infile).group(1)	

	print("Processing file: " + infile + " for AS type: " + astype)

	with open(infile, 'r') as INFILE:
		for line in INFILE:

			if line[0].isdigit():

				cols = line.rstrip().split()

				if astype == "SE":

					#0:ID	1:GeneID	2:geneSymbol	3:chr	4:strand	5:exonStart_0base	6:exonEnd	7:upstreamES	8:upstreamEE	9:downstreamES	10:downstreamEE

					GFF.write(generateGFFline(
						chrom=cols[3],
						astype="SE",
						featureType="gene",
						start=cols[7],
						end=cols[10],
						strand=cols[4],
						ID=f"{args.pre}.SE.{cols[0]}",
						GeneName=cols[1]
					))

					#GFF.write(cols[3] + '\tSE\tgene\t' + cols[7] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.SE.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
					GFF.write(cols[3] + '\tSE\tmRNA\t' + cols[7] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.SE.' + cols[0] + '_iso1;Parent=' + args.pre + '.SE.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
					GFF.write(cols[3] + '\tSE\texon\t' + cols[7] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.SE.' + cols[0] + '_iso1' + '\n'  )
					GFF.write(cols[3] + '\tSE\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.SE.' + cols[0] + '_iso1' + '\n'  )

				if astype == "A3SS":

					if cols[4] == "-":

						GFF.write(cols[3] + '\tA3SS\tgene\t' + cols[5] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A3SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA3SS\tmRNA\t' + cols[5] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A3SS.' + cols[0] + '_iso1_long;Parent=' + args.pre + '.A3SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA3SS\tmRNA\t' + cols[7] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A3SS.' + cols[0] + '_iso1_short;Parent=' + args.pre + '.A3SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[7] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_short' + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_short' + '\n'  )

					if cols[4] == "+":

						GFF.write(cols[3] + '\tA3SS\tgene\t' + cols[9] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A3SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA3SS\tmRNA\t' + cols[9] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A3SS.' + cols[0] + '_iso1_long;Parent=' + args.pre + '.A3SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA3SS\tmRNA\t' + cols[9] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A3SS.' + cols[0] + '_iso1_short;Parent=' + args.pre + '.A3SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_short' + '\n'  )
						GFF.write(cols[3] + '\tA3SS\texon\t' + cols[7] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A3SS.' + cols[0] + '_iso1_short' + '\n'  )

				if astype == "A5SS":

					if cols[4] == "+":

						GFF.write(cols[3] + '\tA5SS\tgene\t' + cols[5] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A5SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA5SS\tmRNA\t' + cols[5] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A5SS.' + cols[0] + '_iso1_long;Parent=' + args.pre + '.A5SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA5SS\tmRNA\t' + cols[7] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A5SS.' + cols[0] + '_iso1_short;Parent=' + args.pre + '.A5SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[7] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_short' + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_short' + '\n'  )

					if cols[4] == "-":

						GFF.write(cols[3] + '\tA5SS\tgene\t' + cols[9] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A5SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA5SS\tmRNA\t' + cols[9] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A5SS.' + cols[0] + '_iso1_long;Parent=' + args.pre + '.A5SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_long' + '\n'  )
						GFF.write(cols[3] + '\tA5SS\tmRNA\t' + cols[9] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.A5SS.' + cols[0] + '_iso1_short;Parent=' + args.pre + '.A5SS.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_short' + '\n'  )
						GFF.write(cols[3] + '\tA5SS\texon\t' + cols[7] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.A5SS.' + cols[0] + '_iso1_short' + '\n'  )

				if astype == "MXE":

					GFF.write(cols[3] + '\tMXE\tgene\t' + cols[9] + '\t' + cols[12] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.MXE.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
					GFF.write(cols[3] + '\tMXE\tmRNA\t' + cols[9] + '\t' + cols[12] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.MXE.' + cols[0] + '_iso1;Parent=' + args.pre + '.MXE.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
					GFF.write(cols[3] + '\tMXE\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.MXE.' + cols[0] + '_iso1' + '\n'  )
					GFF.write(cols[3] + '\tMXE\texon\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.MXE.' + cols[0] + '_iso1' + '\n'  )
					GFF.write(cols[3] + '\tMXE\texon\t' + cols[11] + '\t' + cols[12] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.MXE.' + cols[0] + '_iso1' + '\n'  )
					GFF.write(cols[3] + '\tMXE\tmRNA\t' + cols[9] + '\t' + cols[12] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.MXE.' + cols[0] + '_iso2;Parent=' + args.pre + '.MXE.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
					GFF.write(cols[3] + '\tMXE\texon\t' + cols[9] + '\t' + cols[10] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.MXE.' + cols[0] + '_iso2' + '\n'  )
					GFF.write(cols[3] + '\tMXE\texon\t' + cols[7] + '\t' + cols[8] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.MXE.' + cols[0] + '_iso2' + '\n'  )
					GFF.write(cols[3] + '\tMXE\texon\t' + cols[11] + '\t' + cols[12] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.MXE.' + cols[0] + '_iso2' + '\n'  )

				if astype == "RI":

					GFF.write(cols[3] + '\tRI\tgene\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.RI.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
					GFF.write(cols[3] + '\tRI\tmRNA\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tID=' + args.pre + '.RI.' + cols[0] + '_iso1;Parent=' + args.pre + '.RI.' + cols[0] + ';GeneName=' + cols[1] + '\n'  )
					GFF.write(cols[3] + '\tRI\texon\t' + cols[5] + '\t' + cols[6] + '\t.\t' + cols[4] + '\t.\tParent=' + args.pre + '.RI.' + cols[0] + '_iso1' + '\n'  )


GFF.close()

'''

==> fromGTF.A3SS.txt <==
ID	GeneID	geneSymbol	chr	strand	longExonStart_0base	longExonEnd	shortES	shortEE	flankingES	flankingEE
0	"ENSG00000183878.14"	"UTY"	chrY	-	13358463	13358619	13358463	13358553	13359087	13359222
1	"ENSG00000114374.11"	"USP9Y"	chrY	+	12842224	12842465	12842239	12842465	12841009	12841133
2	"ENSG00000236424.6"	"TSPY10"	chrY	+	9529678	9529771	9529689	9529771	9529437	9529583
3	"ENSG00000258992.4"	"TSPY1"	chrY	+	9468753	9468846	9468764	9468846	9468512	9468658

==> fromGTF.A5SS.txt <==
ID	GeneID	geneSymbol	chr	strand	longExonStart_0base	longExonEnd	shortES	shortEE	flankingES	flankingEE
0	"ENSG00000183878.14"	"UTY"	chrY	-	13355002	13355398	13355374	13355398	13335562	13336335
1	"ENSGR0000198223.13"	"CSF2RA"	chrY	+	1274754	1274842	1274754	1274818	1282677	1282779
2	"ENSG00000182484.13"	"WASH6P"	chrX	+	156022322	156022539	156022322	156022459	156022698	156022834
3	"ENSG00000182484.13"	"WASH6P"	chrX	+	156022322	156022834	156022322	156022539	156023011	156023209

==> fromGTF.MXE.txt <==
ID	GeneID	geneSymbol	chr	strand	1stExonStart_0base	1stExonEnd	2ndExonStart_0base	2ndExonEnd	upstreamES	upstreamEE	downstreamES	downstreamEE
0	"ENSG00000205916.9"	"DAZ4"	chrY	+	24886148	24886220	24893302	24893374	24883763	24883835	24895687	24895759
1	"ENSG00000183878.14"	"UTY"	chrY	-	13358463	13358619	13359087	13359222	13357876	13357969	13359766	13359986
2	"ENSGR0000198223.13"	"CSF2RA"	chrY	+	1300490	1300626	1303922	1304019	1295426	1295456	1305445	1305527
3	"ENSGR0000205755.9"	"CRLF2"	chrY	-	1198561	1198724	1198800	1199145	1196779	1196900	1202401	1202535

==> fromGTF.RI.txt <==
ID	GeneID	geneSymbol	chr	strand	riExonStart_0base	riExonEnd	upstreamES	upstreamEE	downstreamES	downstreamEE
0	"ENSG00000182484.13"	"WASH6P"	chrX	+	156021998	156022459	156021998	156022145	156022313	156022459
1	"ENSG00000182484.13"	"WASH6P"	chrX	+	156021998	156022459	156021998	156022145	156022322	156022459
2	"ENSG00000182484.13"	"WASH6P"	chrX	+	156022313	156022834	156022313	156022459	156022698	156022834
3	"ENSG00000182484.13"	"WASH6P"	chrX	+	156022322	156022834	156022322	156022539	156022698	156022834

==> fromGTF.SE.txt <==
ID	GeneID	geneSymbol	chr	strand	exonStart_0base	exonEnd	upstreamES	upstreamEE	downstreamES	downstreamEE
0	"ENSG00000185894.7"	"BPY2C"	chrY	-	25041768	25041886	25038808	25038914	25043945	25044023
1	"ENSG00000205916.9"	"DAZ4"	chrY	+	24888533	24888605	24886148	24886220	24895687	24895759
2	"ENSG00000187191.13"	"DAZ3"	chrY	-	24784136	24784208	24774349	24774421	24788893	24788965
3	"ENSG00000187191.13"	"DAZ3"	chrY	-	24786513	24786585	24784136	24784208	24788893	24788965

chrY	skipped_exon	gene	25038808	25044023	.	-	.	ID=exon_skip.0;GeneName="ENSG00000185894.7"
chrY	skipped_exon	mRNA	25038808	25044023	.	-	.	ID=exon_skip.0_iso1;Parent=exon_skip.0;GeneName="ENSG00000185894.7"
chrY	skipped_exon	exon	25038808	25038914	.	-	.	Parent=exon_skip.0_iso1
chrY	skipped_exon	exon	25043945	25044023	.	-	.	Parent=exon_skip.0_iso1

'''
