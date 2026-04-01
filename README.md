# RMATs_to_GFF3_Coverter
usage: convert_RMATs_to_GFF3.py [-h] --input INFILE --type ASTYPE [--prefix PRE]

Convert RMATs output into GFF3 ready for sequence extaction - James Wright 2024

optional arguments:
  -h, --help            show this help message and exit
  --input INFILE, -i INFILE
                        RMATS Output File to Convert.
  --type ASTYPE, -t ASTYPE
                        Type of Alt Splicing in the input file. (SE, A3SS, A5SS, RI, MXE)
  --prefix PRE, -o PRE  Set output files prefix. Default=

# RMATs_xls_to_GFF3_Coverter
usage: convert_RMATs_xls_to_GFF3.py [-h] --inputdir INDIR [--prefix PRE]

Convert RMATs output into GFF3 ready for sequence extaction - James Wright 2024

options:
  -h, --help            show this help message and exit
  --inputdir INDIR, -i INDIR
                        RMATS Output Directory with FromGTF files to Convert.
  --prefix PRE, -o PRE  Set FA header prefix and output file prefix. Default=  

# RMATs_mergedxlsx_to_GFF3_Coverter
usage: convert_RMATs_mergedxlsx_to_GFF3.py [-h] --inputdir INDIR [--prefix PRE]

Convert RMATs output into GFF3 ready for sequence extaction - James Wright 2024

options:
  -h, --help            show this help message and exit
  --inputdir INDIR, -i INDIR
                        RMATS Output Directory with FromGTF files to Convert.
  --prefix PRE, -o PRE  Set FA header prefix and output file prefix. Default=

# To build a protein sequence database using the following commands:

 #1.Extract GFF3 from RMATs xls output:
 > python convert_RMATs_xls_to_GFF3.py -i path/to/rmats_xls_files -o example 

 #2.Extract nucleic acid sequences from genome using GFF3 coordinates (Requires gffread tool installed which is available on bioconda):
 #https://ccb.jhu.edu/software/stringtie/gff.shtml#gffread
 > gffread -w transcript.na.fasta -g genome.fa example.fileid.ExtractedAS.gff3

 #3.Translate na sequence into protein sequence / ORFs (use sequence translator tool on my github page):
 #https://github.com/DrJCWright/SequenceTranslator
 > python seqTransV4.py -s -l -o protein.aa.fasta -f -m 15 transcript.na.fasta

 #4.Annotated the protein sequence headers with the correct gene names from the RMATS GFF3 files:
 > perl header_rename.pl example.fileid.ExtractedAS.gff3 protein.aa.fasta