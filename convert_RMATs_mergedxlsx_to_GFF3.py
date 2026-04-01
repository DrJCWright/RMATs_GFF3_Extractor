#!/usr/bin/python3
# Convert RMATs Output into GFF3 
# 

#used to get cmd line arguments 
import argparse, glob, re

#Read command line arguments and create help documentation using argparse
parser = argparse.ArgumentParser(
	description=''' Convert RMATs output into GFF3 ready for sequence extaction - James Wright 2024 ''')

parser.add_argument('--inputdir', '-i', dest='indir', help='RMATS Output Directory with FromGTF files to Convert.', required=True)
parser.add_argument('--prefix', '-o', dest='pre', default='', help='Set FA header prefix and output file prefix. Default=')

def generateGFFline(chrom, astype, featureType, start, end, strand, ID, Parent="", GeneName=""):

	attributes = ""
	if ID:
		attributes += f"ID={ID};"
	
	attributes += f"GeneName={GeneName}"

	if Parent:
		attributes += f";Parent={Parent}"
	
	gff_line = f"{chrom}\t{astype}\t{featureType}\t{start}\t{end}\t.\t{strand}\t.\t{attributes}\n"
	return gff_line

args = parser.parse_args()
ofiles = {}

# Loop each cluster file in the directory open the file and loop each line
# IMR_E7_drugvsIMR_E7_vc_SE_significant.xls
for infile in glob.glob(args.indir +'/*_significant.tsv'):

		print("Processing file: " + infile)
		counter = 0

		#comparison	eventType	ID...1	GeneID	geneSymbol	chr	strand	longExonStart_0base	longExonEnd	shortES	shortEE	flankingES	flankingEE	ID...12	IJC_SAMPLE_1	SJC_SAMPLE_1	IJC_SAMPLE_2	SJC_SAMPLE_2	IncFormLen	SkipFormLen	PValue	FDR	IncLevel1	IncLevel2	IncLevelDifference	file	1stExonStart_0base	1stExonEnd	2ndExonStart_0base	2ndExonEnd	upstreamES	upstreamEE	downstreamES	downstreamEEID...14	riExonStart_0base	riExonEnd	exonStart_0base	exonEnd

		with open(infile, 'r') as INFILE:

			#Get column headers from first line and make into a dictionary for indexing
			header = INFILE.readline().rstrip().split('\t')
			colIndex = { colName: idx for idx, colName in enumerate(header) }

			#print(colIndex) - DEBUG
			print("Column Indexes: ")
			for key in colIndex:
				print(f"  {key}: {colIndex[key]}")


			#Loop the rest of the lines in the file
			for line in INFILE:
				if line.strip() != "":

					cols = line.rstrip().split('\t')
					counter = counter + 1

					astype = cols[colIndex['eventType']]
					fid = cols[colIndex['comparison']]
					if fid not in ofiles:
						ofiles[fid] = open(f"{args.pre}.{fid}.ExtractedAS.gff3", 'w')
						GFF = ofiles[fid]
						GFF.write("##gff-version 3\n")
					else:
						GFF = ofiles[fid]



					if astype == "SE":

						#Debugging - print column indexes
						#print("Processing SE event:")
						#print(f"  chr: {cols[colIndex['chr']]} at index {colIndex['chr']}")
						#print(f"  GeneID: {cols[colIndex['GeneID']]} at index {colIndex['GeneID']}")
						#print(f"  strand: {cols[colIndex['strand']]} at index {colIndex['strand']}")
						#print(f"  upstreamES: {cols[colIndex['upstreamES']]} at index {colIndex['upstreamES']}")
						#print(f"  upstreamEE: {cols[colIndex['upstreamEE']]} at index {colIndex['upstreamEE']}")
						#print(f"  downstreamES: {cols[colIndex['downstreamES']]} at index {colIndex['downstreamES']}")
						#print(f"  downstreamEE: {cols[colIndex['downstreamEE']]} at index {colIndex['downstreamEE']}")

						#0:GeneID	1:geneSymbol	2:chr	3:strand	4:exonStart_0base	5:exonEnd	6:upstreamES	7:upstreamEE	8:downstreamES	9:downstreamEE
						#0:ID	1:GeneID	2:geneSymbol	3:chr	4:strand	5:exonStart_0base	6:exonEnd	7:upstreamES	8:upstreamEE	9:downstreamES	10:downstreamEE

						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="SE",
							featureType="gene",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID=f"{args.pre}.SE.{counter}",
							GeneName=cols[colIndex['GeneID']]
						))
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="SE",
							featureType="mRNA",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID=f"{args.pre}.SE.{counter}_iso1",
							Parent=f"{args.pre}.SE.{counter}",
							GeneName=cols[colIndex['GeneID']]
						))
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="SE",
							featureType="exon",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['upstreamEE']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.SE.{counter}_iso1"
						))
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="SE",
							featureType="exon",
							start=cols[colIndex['downstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.SE.{counter}_iso1"
						))


						#GFF.write(cols[2] + '\tSE\tgene\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.SE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						#GFF.write(cols[2] + '\tSE\tmRNA\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.SE.' + str(counter) + '_iso1;Parent=' + args.pre + '.SE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						#GFF.write(cols[2] + '\tSE\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.SE.' + str(counter) + '_iso1' + '\n'  )
						#GFF.write(cols[2] + '\tSE\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.SE.' + str(counter) + '_iso1' + '\n'  )

					if astype == "A3SS":

						if cols[colIndex['strand']] == "-":

							#0GeneID	1geneSymbol	2chr	3strand	4longExonStart_0base	5longExonEnd	6shortES	7shortEE	8flankingES	9flankingEE
							#GFF.write(cols[2] + '\tA3SS\tgene\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							

							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="gene",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A3SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))

							#GFF.write(cols[2] + '\tA3SS\tmRNA\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="mRNA",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A3SS.{counter}_iso1_long",
								Parent=f"{args.pre}.A3SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))

							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_long"
							))

							#0GeneID	1geneSymbol	2chr	3strand	4longExonStart_0base	5longExonEnd	6shortES	7shortEE	8flankingES	9flankingEE
							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_long"
							))
							#GFF.write(cols[2] + '\tA3SS\tmRNA\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="mRNA",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A3SS.{counter}_iso1_short",
								Parent=f"{args.pre}.A3SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))

							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )
						
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['shortEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_short"
							))

							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )

							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_short"
							))


							
						if cols[colIndex['strand']] == "+":

							#ID	GeneID	geneSymbol	chr	strand	longExonStart_0base	longExonEnd	shortES	shortEE	flankingES	flankingEE
							#GFF.write(cols[2] + '\tA3SS\tgene\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="gene",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A3SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA3SS\tmRNA\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="mRNA",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A3SS.{counter}_iso1_long",
								Parent=f"{args.pre}.A3SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_long"
							))
							
							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_long' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_long"
							))
							
							#GFF.write(cols[2] + '\tA3SS\tmRNA\t' + cols[8] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A3SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="mRNA",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A3SS.{counter}_iso1_short",
								Parent=f"{args.pre}.A3SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_short"
							))
							
							#GFF.write(cols[2] + '\tA3SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A3SS.' + str(counter) + '_iso1_short' + '\n'  )

							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A3SS",
								featureType="exon",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['shortEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A3SS.{counter}_iso1_short"
							))
							
					if astype == "A5SS":

						#0GeneID	1geneSymbol	2chr	3strand	4longExonStart_0base	5longExonEnd	6shortES	7shortEE	8flankingES	9flankingEE

						if cols[colIndex['strand']] == "+":

							#GFF.write(cols[2] + '\tA5SS\tgene\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="gene",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A5SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA5SS\tmRNA\t' + cols[4] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="mRNA",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A5SS.{counter}_iso1_long",
								Parent=f"{args.pre}.A5SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_long"
							))
							
							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_long"
							))
							
							#GFF.write(cols[2] + '\tA5SS\tmRNA\t' + cols[6] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="mRNA",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A5SS.{counter}_iso1_short",
								Parent=f"{args.pre}.A5SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['shortEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_short"
							))
							
							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )

							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_short"
							))


						if cols[colIndex['strand']] == "-":

							#0GeneID	1geneSymbol	2chr	3strand	4longExonStart_0base	5longExonEnd	6shortES	7shortEE	8flankingES	9flankingEE

							#GFF.write(cols[2] + '\tA5SS\tgene\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="gene",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A5SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="mRNA",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A5SS.{counter}_iso1_long",
								Parent=f"{args.pre}.A5SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))
							
							#GFF.write(cols[2] + '\tA5SS\tmRNA\t' + cols[8] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_long"
							))
							
							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_long' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['longExonStart_0base']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_long"
							))
							
							#GFF.write(cols[2] + '\tA5SS\tmRNA\t' + cols[8] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short;Parent=' + args.pre + '.A5SS.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="mRNA",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['longExonEnd']],
								strand=cols[colIndex['strand']],
								ID=f"{args.pre}.A5SS.{counter}_iso1_short",
								Parent=f"{args.pre}.A5SS.{counter}",
								GeneName=cols[colIndex['GeneID']]
							))

							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )
							
							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['flankingES']],
								end=cols[colIndex['flankingEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_short"
							))
							
							#GFF.write(cols[2] + '\tA5SS\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.A5SS.' + str(counter) + '_iso1_short' + '\n'  )

							GFF.write(generateGFFline(
								chrom=cols[colIndex['chr']],
								astype="A5SS",
								featureType="exon",
								start=cols[colIndex['shortES']],
								end=cols[colIndex['shortEE']],
								strand=cols[colIndex['strand']],
								ID="",
								Parent=f"{args.pre}.A5SS.{counter}_iso1_short"
							))



					if astype == "MXE":

						#0GeneID	1geneSymbol	2chr	3strand	41stExonStart_0base	51stExonEnd	62ndExonStart_0base	72ndExonEnd	8upstreamES	9upstreamEE	10downstreamES	11downstreamEE

						#GFF.write(cols[2] + '\tMXE\tgene\t' + cols[8] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.MXE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="gene",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID=f"{args.pre}.MXE.{counter}",
							GeneName=cols[colIndex['GeneID']]
						))
						
						
						#GFF.write(cols[2] + '\tMXE\tmRNA\t' + cols[8] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.MXE.' + str(counter) + '_iso1;Parent=' + args.pre + '.MXE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="mRNA",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID=f"{args.pre}.MXE.{counter}_iso1",
							Parent=f"{args.pre}.MXE.{counter}",
							GeneName=cols[colIndex['GeneID']]
						))

						#GFF.write(cols[2] + '\tMXE\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso1' + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="exon",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['upstreamEE']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.MXE.{counter}_iso1"
						))

						#GFF.write(cols[2] + '\tMXE\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso1' + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="exon",
							start=cols[colIndex['1stExonStart_0base']],
							end=cols[colIndex['1stExonEnd']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.MXE.{counter}_iso1"
						))

						#GFF.write(cols[2] + '\tMXE\texon\t' + cols[10] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso1' + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="exon",
							start=cols[colIndex['downstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.MXE.{counter}_iso1"
						))

						#GFF.write(cols[2] + '\tMXE\tmRNA\t' + cols[8] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.MXE.' + str(counter) + '_iso2;Parent=' + args.pre + '.MXE.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="mRNA",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID=f"{args.pre}.MXE.{counter}_iso2",
							Parent=f"{args.pre}.MXE.{counter}",
							GeneName=cols[colIndex['GeneID']]
						))

						#GFF.write(cols[2] + '\tMXE\texon\t' + cols[8] + '\t' + cols[9] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso2' + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="exon",
							start=cols[colIndex['upstreamES']],
							end=cols[colIndex['upstreamEE']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.MXE.{counter}_iso2"
						))

						#GFF.write(cols[2] + '\tMXE\texon\t' + cols[6] + '\t' + cols[7] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso2' + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="exon",
							start=cols[colIndex['2ndExonStart_0base']],
							end=cols[colIndex['2ndExonEnd']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.MXE.{counter}_iso2"
						))

						#GFF.write(cols[2] + '\tMXE\texon\t' + cols[10] + '\t' + cols[11] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.MXE.' + str(counter) + '_iso2' + '\n'  )

						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="MXE",
							featureType="exon",
							start=cols[colIndex['downstreamES']],
							end=cols[colIndex['downstreamEE']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.MXE.{counter}_iso2"
						))

					if astype == "RI":

						#0GeneID	1geneSymbol	2chr	3strand	4riExonStart_0base	5riExonEnd	6upstreamES	7upstreamEE	8downstreamES	9downstreamEE

						#GFF.write(cols[2] + '\tRI\tgene\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.RI.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="RI",
							featureType="gene",
							start=cols[colIndex['riExonStart_0base']],
							end=cols[colIndex['riExonEnd']],
							strand=cols[colIndex['strand']],
							ID=f"{args.pre}.RI.{counter}",
							GeneName=cols[colIndex['GeneID']]
						))

						#GFF.write(cols[2] + '\tRI\tmRNA\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tID=' + args.pre + '.RI.' + str(counter) + '_iso1;Parent=' + args.pre + '.RI.' + str(counter) + ';GeneName=' + cols[0] + '\n'  )
						
						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="RI",
							featureType="mRNA",
							start=cols[colIndex['riExonStart_0base']],
							end=cols[colIndex['riExonEnd']],
							strand=cols[colIndex['strand']],
							ID=f"{args.pre}.RI.{counter}_iso1",
							Parent=f"{args.pre}.RI.{counter}",
							GeneName=cols[colIndex['GeneID']]
						))

						#GFF.write(cols[2] + '\tRI\texon\t' + cols[4] + '\t' + cols[5] + '\t.\t' + cols[3] + '\t.\tParent=' + args.pre + '.RI.' + str(counter) + '_iso1' + '\n'  )

						GFF.write(generateGFFline(
							chrom=cols[colIndex['chr']],
							astype="RI",
							featureType="exon",
							start=cols[colIndex['riExonStart_0base']],
							end=cols[colIndex['riExonEnd']],
							strand=cols[colIndex['strand']],
							ID="",
							Parent=f"{args.pre}.RI.{counter}_iso1"
						))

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
