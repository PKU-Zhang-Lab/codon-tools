import argparse, os
from Bio import SeqIO

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Split a multi-FASTA file into per-sequence FASTA files.')
parser.add_argument('-i', '--input', default='seq.fasta', help='Input fasta file')
parser.add_argument('-o', '--output', default='.', help='Output directory')
args = parser.parse_args()

input_records = SeqIO.parse(args.input, 'fasta')

for record in input_records:
    filepath = os.path.join(args.output, record.id + '.fasta')
    SeqIO.write(record, filepath, 'fasta-2line')
