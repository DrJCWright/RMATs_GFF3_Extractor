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
#outGFF = args.pre + ".ExtractedAS.gff3"
#GFF = open(outGFF, 'w') 
#GFF.write("##gff-version 3\n")

ofiles = {}

# Loop each cluster file in the directory open the file and loop each line
# IMR_E7_drugvsIMR_E7_vc_SE_significant.xls
for infile in glob.glob(args.indir +'/*significant.xls'):

	astype = ""
	fname = infile.split('/')[-1]
	m = re.match(r'(.*)_(\w+)_significant\.xls', fname)
	if m:
		fid = m.group(1)
		astype = m.group(2)	

		if fid not in ofiles:
			ofiles[fid] = open(f"{args.pre}.{fid}.ExtractedAS.gff3", 'w')
			GFF = ofiles[fid]
			GFF.write("##gff-version 3\n")
		else:
			GFF = ofiles[fid]

		print("Processing file: " + infile + " for AS type: " + astype)
		counter = 0

		with open(infile, 'r') as INFILE:
			for line in INFILE:

				if line.startswith("ENSG"):

					cols = line.rstrip().split()
					counter = counter + 1

					if astype == "SE":

						#0:GeneID	1:geneSymbol	2:chr	3:strand	4:exonStart_0base	5:exonEnd	6:upstreamES	7:upstreamEE	8:downstreamES	9:downstreamEE
						#0:ID	1:GeneID	2:geneSymbol	3:chr	4:strand	5:exonStart_0base	6:exonEnd	7:upstreamES	8:upstreamEE	9:downstreamES	10:downstreamEE

						GFF.write(generateGFFline(
							chrom="chr" + cols[2],
							astype="SE",
							featureType="gene",
							start=cols[6],
							end=cols[9],
							strand=cols[3],
							ID=f"{args.pre}.SE.{counter}",
							GeneName=cols[0]
						))


						#GFF.write("chr" + cols[2] + '\tSE\tgene\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.SE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						GFF.write("chr" + cols[2] + '\tSE\tmRNA\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.SE.' + str(counter) + '_iso1;Parent=' + args.pre + '.SE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						GFF.write("chr" + cols[2] + '\tSE\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.SE.' + str(counter) + '_iso1' + '\n'  )
						GFF.write("chr" + cols[2] + '\tSE\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.SE.' + str(counter) + '_iso1' + '\n'  )

					if astype == "A3SS":

						if cols[3] == "-":

							GFF.write("chr" + cols[2] + '\tA3SS\tgene\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\tmRNA\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\tmRNA\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )

						if cols[3] == "+":

							GFF.write("chr" + cols[2] + '\tA3SS\tgene\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\tmRNA\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\tmRNA\t' + cols[8] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA3SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )

					if astype == "A5SS":

						if cols[3] == "+":

							GFF.write("chr" + cols[2] + '\tA5SS\tgene\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\tmRNA\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\tmRNA\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )

						if cols[3] == "-":

							GFF.write("chr" + cols[2] + '\tA5SS\tgene\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\tmRNA\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\tmRNA\t' + cols[8] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )
							GFF.write("chr" + cols[2] + '\tA5SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )

					if astype == "MXE":

						GFF.write("chr" + cols[2] + '\tMXE\tgene\t' + cols[8] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.MXE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\tmRNA\t' + cols[8] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.MXE.' + str(counter) + '_iso1;Parent=' + args.pre + '.MXE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso1' + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso1' + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\texon\t' + cols[10] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso1' + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\tmRNA\t' + cols[8] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.MXE.' + str(counter) + '_iso2;Parent=' + args.pre + '.MXE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso2' + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso2' + '\n'  )
						GFF.write("chr" + cols[2] + '\tMXE\texon\t' + cols[10] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso2' + '\n'  )

					if astype == "RI":

						GFF.write("chr" + cols[2] + '\tRI\tgene\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.RI.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						GFF.write("chr" + cols[2] + '\tRI\tmRNA\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.RI.' + str(counter) + '_iso1;Parent=' + args.pre + '.RI.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						GFF.write("chr" + cols[2] + '\tRI\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.RI.' + str(counter) + '_iso1' + '\n'  )


for fid in ofiles:
	ofiles[fid].close()
#GFF.close()

'''

Drop ID for xls files:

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
