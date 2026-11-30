#!/usr/bin/env python3
"""
fastq.process.py3_v5.py: Demultiplex FASTQ reads for SHARE-seq dual RNA/ATAC experiment.
This version reads exactly four lines per record and uses fixed positions in the extra_sequence
(for cell barcodes R1, R2, R3) and extracts the P5 barcode from the second part of the header.
It preserves the full raw header (by replacing spaces with underscores) separately for R1 and R2
so that the original read indicator (e.g. "1:N:0:" vs. "2:N:0:") is maintained.
"""

import os
import sys
import gzip
import io
import yaml
import time
from optparse import OptionParser

# ----- Define functions for barcode processing -----
def barcodeSet(barcode):
    bases = "ATCGN"
    bcset = set([barcode])
    for i, c in enumerate(barcode):
        for base in bases:
            if c != base:
                bcset.add(barcode[:i] + base + barcode[i+1:])
    return bcset

def generate_barcode_set(barcode_dict):
    bc_map = {}
    for bc_seq, bc_name in barcode_dict.items():
        for variant in barcodeSet(bc_seq):
            bc_map[variant] = bc_name
    return bc_map

##### BARCODE DICTIONARIES #####
# (For brevity, only a small subset is shown here. In practice, include the full dictionaries.)
R1 = {'ATCACGTT': 'R1.001', 'CGATGTTT': 'R1.002', 'TTAGGCAT': 'R1.003', 'TGACCACT': 'R1.004',
    'ACAGTGGT': 'R1.005', 'GCCAATGT': 'R1.006', 'CAGATCTG': 'R1.007', 'ACTTGATG': 'R1.008',
    'GATCAGCG': 'R1.009', 'TAGCTTGT': 'R1.010', 'GGCTACAG': 'R1.011', 'CTTGTACT': 'R1.012',
    'TGGTTGTT': 'R1.013', 'TCTCGGTT': 'R1.014', 'TAAGCGTT': 'R1.015', 'TCCGTCTT': 'R1.016',
    'TGTACCTT': 'R1.017', 'TTCTGTGT': 'R1.018', 'TCTGCTGT': 'R1.019', 'TTGGAGGT': 'R1.020',
    'TCGAGCGT': 'R1.021', 'TGATACGT': 'R1.022', 'TGCATAGT': 'R1.023', 'TTGACTCT': 'R1.024',
    'TGCGATCT': 'R1.025', 'TTCCTGCT': 'R1.026', 'TAGTGACT': 'R1.027', 'TACAGGAT': 'R1.028',
    'TCCTCAAT': 'R1.029', 'TGTGGTTG': 'R1.030', 'TACTAGTC': 'R1.031', 'TTCCATTG': 'R1.032',
    'TCGAAGTG': 'R1.033', 'TAACGCTG': 'R1.034', 'TTGGTATG': 'R1.035', 'TGAACTGG': 'R1.036',
    'TACTTCGG': 'R1.037', 'TCTCACGG': 'R1.038', 'TCAGGAGG': 'R1.039', 'TAAGTTCG': 'R1.040',
    'TCCAGTCG': 'R1.041', 'TGTATGCG': 'R1.042', 'TCATTGAG': 'R1.043', 'TGGCTCAG': 'R1.044',
    'TATGCCAG': 'R1.045', 'TCAGATTC': 'R1.046', 'TAGTCTTG': 'R1.047', 'TTCAGCTC': 'R1.048',
    'TGTCTATC': 'R1.049', 'TATGTGGC': 'R1.050', 'TTACTCGC': 'R1.051', 'TCGTTAGC': 'R1.052',
    'TACCGAGC': 'R1.053', 'TGTTCTCC': 'R1.054', 'TTCGCACC': 'R1.055', 'TTGCGTAC': 'R1.056',
    'TCTACGAC': 'R1.057', 'TGACAGAC': 'R1.058', 'TAGAACAC': 'R1.059', 'TCATCCTA': 'R1.060',
    'TGCTGATA': 'R1.061', 'TAGACGGA': 'R1.062', 'TGTGAAGA': 'R1.063', 'TCTCTTCA': 'R1.064',
    'TTGTTCCA': 'R1.065', 'TGAAGCCA': 'R1.066', 'TACCACCA': 'R1.067', 'TGCGTGAA': 'R1.068',
    'GGTGAGTT': 'R1.069', 'GATCTCTT': 'R1.070', 'GTGTCCTT': 'R1.071', 'GACGGATT': 'R1.072',
    'GCAACATT': 'R1.073', 'GGTCGTGT': 'R1.074', 'GAATCTGT': 'R1.075', 'GTACATCT': 'R1.076',
    'GAGGTGCT': 'R1.077', 'GCATGGCT': 'R1.078', 'GTTAGCCT': 'R1.079', 'GTCGCTAT': 'R1.080',
    'GGAATGAT': 'R1.081', 'GAGCCAAT': 'R1.082', 'GCTCCTTG': 'R1.083', 'GTAAGGTG': 'R1.084',
    'GAGGATGG': 'R1.085', 'GTTGTCGG': 'R1.086', 'GGATTAGG': 'R1.087', 'GATAGAGG': 'R1.088',
    'GTGTGTCG': 'R1.089', 'GCAATCCG': 'R1.090', 'GACCTTAG': 'R1.091', 'GCCTGTTC': 'R1.092',
    'GCACTGTC': 'R1.093', 'GCTAACTC': 'R1.094', 'GATTCATC': 'R1.095', 'GTCTTGGC': 'R1.096'}
R2 = {'ATCACGTT': 'R2.001', 'CGATGTTT': 'R2.002', 'TTAGGCAT': 'R2.003', 'TGACCACT': 'R2.004',
    'ACAGTGGT': 'R2.005', 'GCCAATGT': 'R2.006', 'CAGATCTG': 'R2.007', 'ACTTGATG': 'R2.008',
    'GATCAGCG': 'R2.009', 'TAGCTTGT': 'R2.010', 'GGCTACAG': 'R2.011', 'CTTGTACT': 'R2.012',
    'TGGTTGTT': 'R2.013', 'TCTCGGTT': 'R2.014', 'TAAGCGTT': 'R2.015', 'TCCGTCTT': 'R2.016',
    'TGTACCTT': 'R2.017', 'TTCTGTGT': 'R2.018', 'TCTGCTGT': 'R2.019', 'TTGGAGGT': 'R2.020',
    'TCGAGCGT': 'R2.021', 'TGATACGT': 'R2.022', 'TGCATAGT': 'R2.023', 'TTGACTCT': 'R2.024',
    'TGCGATCT': 'R2.025', 'TTCCTGCT': 'R2.026', 'TAGTGACT': 'R2.027', 'TACAGGAT': 'R2.028',
    'TCCTCAAT': 'R2.029', 'TGTGGTTG': 'R2.030', 'TACTAGTC': 'R2.031', 'TTCCATTG': 'R2.032',
    'TCGAAGTG': 'R2.033', 'TAACGCTG': 'R2.034', 'TTGGTATG': 'R2.035', 'TGAACTGG': 'R2.036',
    'TACTTCGG': 'R2.037', 'TCTCACGG': 'R2.038', 'TCAGGAGG': 'R2.039', 'TAAGTTCG': 'R2.040',
    'TCCAGTCG': 'R2.041', 'TGTATGCG': 'R2.042', 'TCATTGAG': 'R2.043', 'TGGCTCAG': 'R2.044',
    'TATGCCAG': 'R2.045', 'TCAGATTC': 'R2.046', 'TAGTCTTG': 'R2.047', 'TTCAGCTC': 'R2.048',
    'TGTCTATC': 'R2.049', 'TATGTGGC': 'R2.050', 'TTACTCGC': 'R2.051', 'TCGTTAGC': 'R2.052',
    'TACCGAGC': 'R2.053', 'TGTTCTCC': 'R2.054', 'TTCGCACC': 'R2.055', 'TTGCGTAC': 'R2.056',
    'TCTACGAC': 'R2.057', 'TGACAGAC': 'R2.058', 'TAGAACAC': 'R2.059', 'TCATCCTA': 'R2.060',
    'TGCTGATA': 'R2.061', 'TAGACGGA': 'R2.062', 'TGTGAAGA': 'R2.063', 'TCTCTTCA': 'R2.064',
    'TTGTTCCA': 'R2.065', 'TGAAGCCA': 'R2.066', 'TACCACCA': 'R2.067', 'TGCGTGAA': 'R2.068',
    'GGTGAGTT': 'R2.069', 'GATCTCTT': 'R2.070', 'GTGTCCTT': 'R2.071', 'GACGGATT': 'R2.072',
    'GCAACATT': 'R2.073', 'GGTCGTGT': 'R2.074', 'GAATCTGT': 'R2.075', 'GTACATCT': 'R2.076',
    'GAGGTGCT': 'R2.077', 'GCATGGCT': 'R2.078', 'GTTAGCCT': 'R2.079', 'GTCGCTAT': 'R2.080',
    'GGAATGAT': 'R2.081', 'GAGCCAAT': 'R2.082', 'GCTCCTTG': 'R2.083', 'GTAAGGTG': 'R2.084',
    'GAGGATGG': 'R2.085', 'GTTGTCGG': 'R2.086', 'GGATTAGG': 'R2.087', 'GATAGAGG': 'R2.088',
    'GTGTGTCG': 'R2.089', 'GCAATCCG': 'R2.090', 'GACCTTAG': 'R2.091', 'GCCTGTTC': 'R2.092',
    'GCACTGTC': 'R2.093', 'GCTAACTC': 'R2.094', 'GATTCATC': 'R2.095', 'GTCTTGGC': 'R2.096'}
R3 = {'ATCACGTT': 'R3.001', 'CGATGTTT': 'R3.002', 'TTAGGCAT': 'R3.003', 'TGACCACT': 'R3.004',
    'ACAGTGGT': 'R3.005', 'GCCAATGT': 'R3.006', 'CAGATCTG': 'R3.007', 'ACTTGATG': 'R3.008',
    'GATCAGCG': 'R3.009', 'TAGCTTGT': 'R3.010', 'GGCTACAG': 'R3.011', 'CTTGTACT': 'R3.012',
    'TGGTTGTT': 'R3.013', 'TCTCGGTT': 'R3.014', 'TAAGCGTT': 'R3.015', 'TCCGTCTT': 'R3.016',
    'TGTACCTT': 'R3.017', 'TTCTGTGT': 'R3.018', 'TCTGCTGT': 'R3.019', 'TTGGAGGT': 'R3.020',
    'TCGAGCGT': 'R3.021', 'TGATACGT': 'R3.022', 'TGCATAGT': 'R3.023', 'TTGACTCT': 'R3.024',
    'TGCGATCT': 'R3.025', 'TTCCTGCT': 'R3.026', 'TAGTGACT': 'R3.027', 'TACAGGAT': 'R3.028',
    'TCCTCAAT': 'R3.029', 'TGTGGTTG': 'R3.030', 'TACTAGTC': 'R3.031', 'TTCCATTG': 'R3.032',
    'TCGAAGTG': 'R3.033', 'TAACGCTG': 'R3.034', 'TTGGTATG': 'R3.035', 'TGAACTGG': 'R3.036',
    'TACTTCGG': 'R3.037', 'TCTCACGG': 'R3.038', 'TCAGGAGG': 'R3.039', 'TAAGTTCG': 'R3.040',
    'TCCAGTCG': 'R3.041', 'TGTATGCG': 'R3.042', 'TCATTGAG': 'R3.043', 'TGGCTCAG': 'R3.044',
    'TATGCCAG': 'R3.045', 'TCAGATTC': 'R3.046', 'TAGTCTTG': 'R3.047', 'TTCAGCTC': 'R3.048',
    'TGTCTATC': 'R3.049', 'TATGTGGC': 'R3.050', 'TTACTCGC': 'R3.051', 'TCGTTAGC': 'R3.052',
    'TACCGAGC': 'R3.053', 'TGTTCTCC': 'R3.054', 'TTCGCACC': 'R3.055', 'TTGCGTAC': 'R3.056',
    'TCTACGAC': 'R3.057', 'TGACAGAC': 'R3.058', 'TAGAACAC': 'R3.059', 'TCATCCTA': 'R3.060',
    'TGCTGATA': 'R3.061', 'TAGACGGA': 'R3.062', 'TGTGAAGA': 'R3.063', 'TCTCTTCA': 'R3.064',
    'TTGTTCCA': 'R3.065', 'TGAAGCCA': 'R3.066', 'TACCACCA': 'R3.067', 'TGCGTGAA': 'R3.068',
    'GGTGAGTT': 'R3.069', 'GATCTCTT': 'R3.070', 'GTGTCCTT': 'R3.071', 'GACGGATT': 'R3.072',
    'GCAACATT': 'R3.073', 'GGTCGTGT': 'R3.074', 'GAATCTGT': 'R3.075', 'GTACATCT': 'R3.076',
    'GAGGTGCT': 'R3.077', 'GCATGGCT': 'R3.078', 'GTTAGCCT': 'R3.079', 'GTCGCTAT': 'R3.080',
    'GGAATGAT': 'R3.081', 'GAGCCAAT': 'R3.082', 'GCTCCTTG': 'R3.083', 'GTAAGGTG': 'R3.084',
    'GAGGATGG': 'R3.085', 'GTTGTCGG': 'R3.086', 'GGATTAGG': 'R3.087', 'GATAGAGG': 'R3.088',
    'GTGTGTCG': 'R3.089', 'GCAATCCG': 'R3.090', 'GACCTTAG': 'R3.091', 'GCCTGTTC': 'R3.092',
    'GCACTGTC': 'R3.093', 'GCTAACTC': 'R3.094', 'GATTCATC': 'R3.095', 'GTCTTGGC': 'R3.096'}
P5revcomp = {'GCGATCTA': 'P1.01', 'ATAGAGAG': 'P1.02', 'AGAGGATA': 'P1.03', 'TCTACTCT': 'P1.04',
    'CTCCTTAC': 'P1.05', 'TATGCAGT': 'P1.06', 'TACTCCTT': 'P1.07', 'AGGCTTAG': 'P1.08',
    'GATTTCCA': 'P1.09', 'ATCATGTT': 'P1.10', 'TTTCATCA': 'P1.11', 'AGTCCGAC': 'P1.12',
    'GCTAGAAA': 'P1.13', 'CTTGGTTA': 'P1.14', 'CGATACAC': 'P1.15', 'TTGATGGA': 'P1.16',
    'TGCACGAA': 'P1.17', 'GGCAACCT': 'P1.18', 'ACATAAGG': 'P1.19', 'CGTTGCTG': 'P1.20',
    'ATTGAACC': 'P1.21', 'ACGAATGT': 'P1.22', 'TGGGAATC': 'P1.23', 'GCAGTCCG': 'P1.24',
    'GAACGGCT': 'P1.25', 'GACCCAAT': 'P1.26', 'AGTATGCA': 'P1.27', 'CCAAGCCC': 'P1.28',
    'GCCACGTC': 'P1.29', 'AAATTTGC': 'P1.30', 'GAGGCTGC': 'P1.31', 'AACTCGGA': 'P1.32',
    'CTTAATGC': 'P1.33', 'GTTATCGT': 'P1.34', 'CCCGCAGG': 'P1.35', 'AACAATCA': 'P1.36',
    'TCCGTGCC': 'P1.37', 'GAATGATC': 'P1.38', 'ATGACCAT': 'P1.39', 'TTGGTACG': 'P1.40',
    'TAAACTGG': 'P1.41', 'GGGCCGGT': 'P1.42', 'ACTTCTAG': 'P1.43', 'ATCTGGCG': 'P1.44',
    'CCATGTGA': 'P1.45', 'TCGAGTTC': 'P1.46', 'AACGGTGG': 'P1.47', 'GTAACTTA': 'P1.48',
    'CACGTCTC': 'P1.49', 'TTAGGCAA': 'P1.50', 'CAAGTTAA': 'P1.51', 'TGTTAAAG': 'P1.52',
    'GGTCTACG': 'P1.53', 'CGCAAATA': 'P1.54', 'TCCTGGAT': 'P1.55', 'CAGGAACA': 'P1.56',
    'CTGCGCGT': 'P1.57', 'TCGCCAGA': 'P1.58', 'TGTAGATT': 'P1.59', 'GGTCAGTA': 'P1.60',
    'CCCTATCG': 'P1.61', 'TTCTAAGT': 'P1.62', 'AGATCTCT': 'P1.63', 'CCTTCACC': 'P1.64',
    'CATTCGAT': 'P1.65', 'GCTCTTGA': 'P1.66', 'ACGTGGGC': 'P1.67', 'ACCGCCCA': 'P1.68',
    'TCCAAGGG': 'P1.69', 'ACGGTAAT': 'P1.70', 'CTCGGACT': 'P1.71', 'CAACAAGT': 'P1.72',
    'TGTATTAC': 'P1.73', 'TAGACGCC': 'P1.74', 'AGCAGCGC': 'P1.75', 'AATGGCAC': 'P1.76',
    'CATACCTA': 'P1.77', 'TAGGTGTT': 'P1.78', 'GTTCGGAG': 'P1.79', 'TGCCGTTG': 'P1.80',
    'CTACATTG': 'P1.81', 'GGGTAGCC': 'P1.82', 'CGGACTTT': 'P1.83', 'CCGCGGAA': 'P1.84',
    'AAGTGCCT': 'P1.85', 'CACTGAAG': 'P1.86', 'CTACCGGC': 'P1.87', 'GGATTGAA': 'P1.88',
    'GTGTGTGG': 'P1.89', 'GATAATAT': 'P1.90', 'TGCTTCGG': 'P1.91', 'ACCGATAC': 'P1.92'}
P5fwdstr  = { 'TAGATCGC': 'P1.01', 'CTCTCTAT': 'P1.02', 'TATCCTCT': 'P1.03', 'AGAGTAGA': 'P1.04',
    'GTAAGGAG': 'P1.05', 'ACTGCATA': 'P1.06', 'AAGGAGTA': 'P1.07', 'CTAAGCCT': 'P1.08',
    'TGGAAATC': 'P1.09', 'AACATGAT': 'P1.10', 'TGATGAAA': 'P1.11', 'GTCGGACT': 'P1.12',
    'TTTCTAGC': 'P1.13', 'TAACCAAG': 'P1.14', 'GTGTATCG': 'P1.15', 'TCCATCAA': 'P1.16',
    'TTCGTGCA': 'P1.17', 'AGGTTGCC': 'P1.18', 'CCTTATGT': 'P1.19', 'CAGCAACG': 'P1.20',
    'GGTTCAAT': 'P1.21', 'ACATTCGT': 'P1.22', 'GATTCCCA': 'P1.23', 'CGGACTGC': 'P1.24',
    'AGCCGTTC': 'P1.25', 'ATTGGGTC': 'P1.26', 'TGCATACT': 'P1.27', 'GGGCTTGG': 'P1.28',
    'GACGTGGC': 'P1.29', 'GCAAATTT': 'P1.30', 'GCAGCCTC': 'P1.31', 'TCCGAGTT': 'P1.32',
    'GCATTAAG': 'P1.33', 'ACGATAAC': 'P1.34', 'CCTGCGGG': 'P1.35', 'TGATTGTT': 'P1.36',
    'GGCACGGA': 'P1.37', 'GATCATTC': 'P1.38', 'ATGGTCAT': 'P1.39', 'CGTACCAA': 'P1.40',
    'CCAGTTTA': 'P1.41', 'ACCGGCCC': 'P1.42', 'CTAGAAGT': 'P1.43', 'CGCCAGAT': 'P1.44',
    'TCACATGG': 'P1.45', 'GAACTCGA': 'P1.46', 'CCACCGTT': 'P1.47', 'TAAGTTAC': 'P1.48',
    'GAGACGTG': 'P1.49', 'TTGCCTAA': 'P1.50', 'TTAACTTG': 'P1.51', 'CTTTAACA': 'P1.52',
    'CGTAGACC': 'P1.53', 'TATTTGCG': 'P1.54', 'ATCCAGGA': 'P1.55', 'TGTTCCTG': 'P1.56',
    'ACGCGCAG': 'P1.57', 'TCTGGCGA': 'P1.58', 'AATCTACA': 'P1.59', 'TACTGACC': 'P1.60',
    'CGATAGGG': 'P1.61', 'ACTTAGAA': 'P1.62', 'AGAGATCT': 'P1.63', 'GGTGAAGG': 'P1.64',
    'ATCGAATG': 'P1.65', 'TCAAGAGC': 'P1.66', 'GCCCACGT': 'P1.67', 'TGGGCGGT': 'P1.68',
    'CCCTTGGA': 'P1.69', 'ATTACCGT': 'P1.70', 'AGTCCGAG': 'P1.71', 'ACTTGTTG': 'P1.72',
    'GTAATACA': 'P1.73', 'GGCGTCTA': 'P1.74', 'GCGCTGCT': 'P1.75', 'GTGCCATT': 'P1.76',
    'TAGGTATG': 'P1.77', 'AACACCTA': 'P1.78', 'CTCCGAAC': 'P1.79', 'CAACGGCA': 'P1.80',
    'CAATGTAG': 'P1.81', 'GGCTACCC': 'P1.82', 'AAAGTCCG': 'P1.83', 'TTCCGCGG': 'P1.84',
    'AGGCACTT': 'P1.85', 'CTTCAGTG': 'P1.86', 'GCCGGTAG': 'P1.87', 'TTCAATCC': 'P1.88',
    'CCACACAC': 'P1.89', 'ATATTATC': 'P1.90', 'CCGAAGCA': 'P1.91', 'GTATCGGT': 'P1.92'}

# ----- Option Parsing -----
parser = OptionParser(description="Demultiplex FASTQ reads for SHARE-seq experiment")
parser.add_option("-a", "--fastq1", dest="fastq1", help="Path to FASTQ file (Read1)", metavar="FILE")
parser.add_option("-b", "--fastq2", dest="fastq2", help="Path to FASTQ file (Read2)", metavar="FILE")
parser.add_option("-y", "--yaml", dest="config_file", help="Path to YAML configuration file", metavar="FILE")
parser.add_option("--out", dest="out_dir", help="Output directory", metavar="DIR")
parser.add_option("-t", "--chemistry", dest="chemistry", help="P5 chemistry (rev/fwd)", metavar="CHEM", default="rev")
parser.add_option("--qc", action="store_true", dest="qc", help="QC mode: process only a subset of reads")
(options, args) = parser.parse_args()

if not (options.fastq1 and options.fastq2 and options.config_file and options.out_dir and options.chemistry):
    parser.print_help()
    sys.exit(1)

qcreads = 3000000 if options.qc else float('inf')
CORES = 24

# ----- Set Up Output Directories -----
if not os.path.exists(options.out_dir):
    os.makedirs(options.out_dir)
os.makedirs(os.path.join(options.out_dir, "logs"), exist_ok=True)
os.makedirs(os.path.join(options.out_dir, "fastqs"), exist_ok=True)

def log_message(msg):
    ts = time.strftime("[%Y-%m-%d %H:%M:%S]")
    print(f"{ts} {msg}")

log_message("Pipeline started.")

# ----- Extract Sample Names from YAML -----
with open(options.config_file, 'r') as f:
    config = yaml.safe_load(f)
sample_names = [proj['Name'] for proj in config.values()]
sample_list_path = os.path.join(options.out_dir, "sample_list.txt")
with open(sample_list_path, "w") as f:
    for s in sample_names:
        f.write(s + "\n")
log_message(f"Extracted sample list: {len(sample_names)} samples.")

# ----- Build Mappings: P5 barcode -> Sample Name and Sample Type -----
project = {}
sampletype = {}
for key, meta in config.items():
    if "Project" in key:
        outName = meta['Name']
        outType = meta['Type']
        for primer in meta['Primer']:
            project[primer] = outName
            sampletype[primer] = outType

# ----- Generate Barcode Sets -----
r1set = generate_barcode_set(R1)
r2set = generate_barcode_set(R2)
r3set = generate_barcode_set(R3)
if options.chemistry == "rev":
    p5set = generate_barcode_set(P5revcomp)
elif options.chemistry == "fwd":
    p5set = generate_barcode_set(P5fwdstr)
else:
    sys.exit("Invalid chemistry option.")

# ----- Remove Existing Output FASTQ Files -----
for proj in project.values():
    for suffix in [".R1.fq", ".R2.fq"]:
        out_file = os.path.join(options.out_dir, proj + suffix)
        if os.path.exists(out_file):
            os.remove(out_file)

# ----- Open Output File Handles -----
files_r1 = {}
files_r2 = {}
for proj in project.values():
    out_r1 = os.path.join(options.out_dir, proj + ".R1.fq")
    out_r2 = os.path.join(options.out_dir, proj + ".R2.fq")
    files_r1[proj] = io.BufferedWriter(open(out_r1, 'wb'))
    files_r2[proj] = io.BufferedWriter(open(out_r2, 'wb'))

# ----- Open Input FASTQ Files -----
p1_rds = io.BufferedReader(gzip.open(options.fastq1, 'rb'))
p2_rds = io.BufferedReader(gzip.open(options.fastq2, 'rb'))

# ----- Main Processing Loop: Read exactly 4 lines per record -----
i = 0       # Total read pairs processed
good_r = 0  # Successfully demultiplexed pairs
start_time = time.process_time()

while True:
    rec1 = [p1_rds.readline() for _ in range(4)]
    rec2 = [p2_rds.readline() for _ in range(4)]
    if not rec1[0]:
        break

    # Decode the record lines
    seqhead1 = rec1[0].decode("utf-8", errors="replace").strip()
    seq1     = rec1[1].rstrip()
    plus1    = rec1[2].rstrip()
    qual1    = rec1[3].rstrip()

    seqhead2 = rec2[0].decode("utf-8", errors="replace").strip()
    seq2     = rec2[1].rstrip()
    plus2    = rec2[2].rstrip()
    qual2    = rec2[3].rstrip()

    i += 1

    # --- Parse header from R1 ---
    header_parts = seqhead1.split(" ")
    if len(header_parts) < 2:
        continue
    header_info = header_parts[0]
    read_info   = header_parts[1]

    header_info_parts = header_info.split(":")
    if len(header_info_parts) < 8:
        continue
    extra_sequence = header_info_parts[7]
    if len(extra_sequence) < 91:
        continue

    # Extract cell barcodes from extra_sequence using fixed positions
    r1 = extra_sequence[7:15].upper()
    r2 = extra_sequence[45:53].upper()
    r3 = extra_sequence[83:91].upper()

    # Extract P5 barcode from R1's read_info: split on ":" then on "+"
    read_info_parts = read_info.split(":")
    if len(read_info_parts) < 4:
        continue
    index_sequences = read_info_parts[3]
    index_seq_parts = index_sequences.split("+")
    if len(index_seq_parts) != 2:
        continue
    p5 = index_seq_parts[1].upper()

    if (r1 not in r1set) or (r2 not in r2set) or (r3 not in r3set) or (p5 not in p5set):
        continue
    bc_r1 = r1set[r1]
    bc_r2 = r2set[r2]
    bc_r3 = r3set[r3]
    bc_p5 = p5set[p5]
    barcode = bc_r1 + "," + bc_r2 + "," + bc_r3 + "," + bc_p5

    if bc_p5 not in project:
        continue
    sample_name = project[bc_p5]
    stype = sampletype[bc_p5]

    # Construct new headers separately for R1 and R2:
    new_header_r1 = seqhead1.replace(" ", "_") + "_" + barcode
    new_header_r2 = seqhead2.replace(" ", "_") + "_" + barcode

    # For RNA libraries, append UMI (from R2) to both headers
    if stype == "RNA":
        UMI = seq2[0:10].decode("utf-8", errors="replace")
        new_header_r1 = new_header_r1 + "_" + UMI
        new_header_r2 = new_header_r2 + "_" + UMI

    # Write out the complete FASTQ record for R1 and R2
    files_r1[sample_name].write((new_header_r1 + "\n").encode())
    files_r1[sample_name].write(seq1 + b"\n")
    files_r1[sample_name].write(plus1 + b"\n")
    files_r1[sample_name].write(qual1 + b"\n")

    files_r2[sample_name].write((new_header_r2 + "\n").encode())
    files_r2[sample_name].write(seq2 + b"\n")
    files_r2[sample_name].write(plus2 + b"\n")
    files_r2[sample_name].write(qual2 + b"\n")
    
    good_r += 1

    if i % 100000 == 0:
        log_message(f"Processed {i} read pairs")
    if i >= qcreads:
        break

log_message(f"{good_r} successfully demultiplexed for {options.out_dir}")
perc = (good_r / i * 100) if i > 0 else 0
log_message(f"{perc:.2f}% reads demultiplexed")
elapsed_time = (time.process_time() - start_time) / 60
log_message(f"Processing completed in {elapsed_time:.2f} minutes")

