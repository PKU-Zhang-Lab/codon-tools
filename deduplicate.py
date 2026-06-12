import argparse
from Bio import SeqIO

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Remove duplicate sequences from a FASTA file.')
parser.add_argument('-i', '--input', default='seq.fasta', help='Input fasta file')
parser.add_argument('-o', '--output', default='seq-nr.fasta', help='Output fasta file')
args = parser.parse_args()

seqs = []
input_records = SeqIO.parse(args.input, 'fasta')
output_records = []

for record in input_records:
    seq = record.seq.upper()
    if seq not in seqs:
        output_records.append(record)
        seqs.append(seq)

SeqIO.write(output_records, args.output, 'fasta-2line')
